//! A carve and its labels on the machine's threads, each with a carve of its own of the same body
//! and motion, so that none shares state. The cells come out in one order however many threads
//! there are, so what is built from them does not depend on that.

use std::sync::{
    Condvar, Mutex, MutexGuard, PoisonError,
    atomic::{AtomicUsize, Ordering},
};

use super::{
    Carve, Cells, Fine, Label, Outcome, Room, SHARE,
    walk::{Followed, Job, Net, Sys},
};
use crate::{Error, Result, ctx::Ctx as Run, math::Point3, sweep::Motion, threads, topo::Brep};

/// `make` of each of `0..n`, in order, each thread with a carve and a net of its own of the same
/// body and motion as `net`, which is the calling thread's, and what `own` gives it. No thread is
/// put to work for fewer than [`SHARE`] of them.
pub(super) fn each<S, T: Send>(
    net: &Net,
    of: (&Brep, &Motion),
    n: usize,
    own: &(dyn Fn() -> Option<S> + Sync),
    make: &(dyn Fn(&Net, &S, usize) -> T + Sync),
) -> Result<Vec<T>> {
    each_of(SHARE, net, of, n, own, make)
}

/// [`each`] with no thread put to work for fewer than `share`: one for work that takes long.
pub(super) fn each_of<S, T: Send>(
    share: usize,
    net: &Net,
    (body, motion): (&Brep, &Motion),
    n: usize,
    own: &(dyn Fn() -> Option<S> + Sync),
    make: &(dyn Fn(&Net, &S, usize) -> T + Sync),
) -> Result<Vec<T>> {
    let next = AtomicUsize::new(0);
    let parts = Mutex::new(Vec::new());
    let run = net.run;
    let work = |net: &Net| {
        let Some(own) = own() else { return };
        let mut mine = Vec::new();
        while !run.is_canceled() {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                break;
            }
            mine.push((i, make(net, &own, i)));
        }
        let mut parts = parts.lock().unwrap_or_else(PoisonError::into_inner);
        parts.append(&mut mine);
    };
    let (sheets, side) = (&net.sheets, net.side);
    if n > share {
        threads::spread(n / share, || {
            if let Some(carve) = Carve::new(body, motion)
                && let Ok(net) = Net::new(run, &carve, body, sheets.clone(), side)
            {
                work(&net);
            }
        });
    }
    // What no thread took, where there were few or none could make a net of its own.
    work(net);
    run.poll()?;
    let mut parts = parts.into_inner().unwrap_or_else(PoisonError::into_inner);
    parts.sort_unstable_by_key(|x| x.0);
    Ok(parts.into_iter().map(|x| x.1).collect())
}

/// Curves to follow from corners, by one thread that says which and what comes of each, and others
/// that help it follow them. What comes of them is asked for in the order they were given, so it
/// does not depend on how many threads there are. A thread that follows one has the others help it
/// tell whether the body holds the places on it.
pub(super) struct Crew {
    state: Mutex<Orders>,
    changed: Condvar,
}

#[derive(Default)]
struct Orders {
    jobs: Vec<Job>,
    done: Vec<Option<Followed>>,
    /// How many of the jobs are taken.
    taken: usize,
    asked: Vec<Places>,
    /// How many times places have been asked of.
    times: usize,
    over: bool,
}

/// Whether the body holds a place, at an instant that it does.
type Held = Result<Option<(f64, f64)>>;

/// Places on a curve, of which the first the body holds is asked for.
struct Places {
    /// Which time these were asked.
    time: usize,
    sys: Sys,
    at: Vec<Point3>,
    /// How many are taken, and how many of these are not done.
    taken: usize,
    busy: usize,
    /// The first found held, or not told.
    first: Option<(usize, Held)>,
}

impl Places {
    /// How many are to be read: none past the first found.
    fn upto(&self) -> usize {
        self.first.as_ref().map_or(self.at.len(), |f| f.0)
    }
}

/// What a thread of a crew does next.
enum Work {
    Follow(usize, Job),
    /// Whether the body holds the place, by the time asked and its number.
    Read(usize, usize, Sys, Point3),
}

/// Ends a crew's work when let go, by a panic too, as none may wait for a thread that is gone.
struct Ends<'a>(&'a Crew, bool);

impl Drop for Ends<'_> {
    fn drop(&mut self) {
        if self.1 {
            self.0.orders().over = true;
            self.0.changed.notify_all();
        }
    }
}

impl Crew {
    fn orders(&self) -> MutexGuard<'_, Orders> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Orders `job`, and says by what number to ask for what comes of it.
    pub(super) fn order(&self, job: Job) -> usize {
        let mut o = self.orders();
        o.jobs.push(job);
        o.done.push(None);
        self.changed.notify_all();
        o.jobs.len() - 1
    }

    /// Lets go of the jobs that no thread has taken, and that are not asked for.
    pub(super) fn drop_orders(&self) {
        let mut o = self.orders();
        o.taken = o.jobs.len();
    }

    /// The next work, once there is some: places first, as another waits for them, and a curve to
    /// follow only where `any`. `None` once the work is over, or where `until` says to wait no longer.
    fn next<'a>(
        &'a self,
        mut o: MutexGuard<'a, Orders>,
        any: bool,
        until: impl Fn(&Orders) -> bool,
    ) -> (MutexGuard<'a, Orders>, Option<Work>) {
        loop {
            if o.over || until(&o) {
                return (o, None);
            }
            if let Some(p) = o.asked.iter_mut().find(|p| p.taken < p.upto()) {
                p.taken += 1;
                p.busy += 1;
                let i = p.taken - 1;
                let work = Work::Read(p.time, i, p.sys, p.at[i]);
                return (o, Some(work));
            }
            if any && let Some(job) = o.jobs.get(o.taken).cloned() {
                o.taken += 1;
                let i = o.taken - 1;
                return (o, Some(Work::Follow(i, job)));
            }
            o = self.changed.wait(o).unwrap_or_else(PoisonError::into_inner);
        }
    }

    fn work(&self, net: &Net, work: Work) {
        match work {
            Work::Follow(i, job) => {
                let what = net.follow_one(job, self);
                self.orders().done[i] = Some(what);
            }
            Work::Read(time, i, sys, p) => {
                let what = net.hidden(sys, p);
                let mut o = self.orders();
                if let Some(p) = o.asked.iter_mut().find(|p| p.time == time) {
                    p.busy -= 1;
                    if !matches!(what, Ok(None)) && i < p.upto() {
                        p.first = Some((i, what));
                    }
                }
            }
        }
        self.changed.notify_all();
    }

    /// What comes of job `i`, asked for once; `net`'s own thread works on others while it waits.
    /// `None` where a thread was lost, whose panic is then the caller's.
    pub(super) fn ask(&self, net: &Net, i: usize) -> Option<Followed> {
        loop {
            let (mut o, work) = self.next(self.orders(), true, |o| o.done[i].is_some());
            let Some(work) = work else {
                return o.done[i].take();
            };
            drop(o);
            self.work(net, work);
        }
    }

    /// The first of the places `at` on a curve of `sys` that the solid hides ([`Net::hidden`]), and
    /// the instant found; `net`'s own thread reads some of them.
    pub(super) fn first_held(
        &self,
        net: &Net,
        sys: Sys,
        at: Vec<Point3>,
    ) -> Result<Option<(usize, (f64, f64))>> {
        let time = {
            let mut o = self.orders();
            o.times += 1;
            let time = o.times;
            o.asked.push(Places {
                time,
                sys,
                at,
                taken: 0,
                busy: 0,
                first: None,
            });
            time
        };
        self.changed.notify_all();
        let of = |o: &Orders| o.asked.iter().position(|p| p.time == time);
        let done = |o: &Orders| {
            of(o).is_some_and(|k| o.asked[k].busy == 0 && o.asked[k].taken >= o.asked[k].upto())
        };
        loop {
            let (mut o, work) = self.next(self.orders(), false, done);
            let Some(work) = work else {
                let whole = done(&o);
                let own = of(&o).map(|k| o.asked.remove(k));
                return match own.filter(|_| whole) {
                    Some(p) => match p.first {
                        Some((i, held)) => Ok(held?.map(|at| (i, at))),
                        None => Ok(None),
                    },
                    None => Err(Error::Unsupported(
                        "a sweep by carving: a thread that follows its curves was lost".into(),
                    )),
                };
            };
            drop(o);
            self.work(net, work);
        }
    }
}

/// `lead` of `net` with a crew whose other threads each have a carve and a net of their own of the
/// same body and motion, made once there is a job for them.
pub(super) fn crewed<T>(
    net: &mut Net,
    (body, motion): (&Brep, &Motion),
    lead: impl FnOnce(&mut Net, &Crew) -> T,
) -> T {
    let crew = Crew {
        state: Mutex::default(),
        changed: Condvar::new(),
    };
    let (run, sheets, side) = (net.run, net.sheets.clone(), net.side);
    let help = || {
        let mut ends = Ends(&crew, true);
        {
            let mut o = crew.orders();
            while !o.over && o.taken == o.jobs.len() && o.asked.is_empty() {
                o = (crew.changed.wait(o)).unwrap_or_else(PoisonError::into_inner);
            }
            if o.over {
                return;
            }
        }
        if let Some(carve) = Carve::new(body, motion)
            && let Ok(net) = Net::new(run, &carve, body, sheets.clone(), side)
        {
            while let (o, Some(work)) = crew.next(crew.orders(), true, |_| false) {
                drop(o);
                crew.work(&net, work);
            }
        }
        ends.1 = false;
    };
    threads::beside(help, || {
        let _ends = Ends(&crew, true);
        lead(net, &crew)
    })
}

/// Carves `body` moved by `motion` down to cells no larger than `resolution`, the stated resolution:
/// nothing smaller than it is promised to be told apart. The finest wall cells are in the order of
/// their places, with `label` of each; `carve` is that carve, for the calling thread's own part. `None`
/// where a level comes to `most` wall cells or more.
pub(super) fn carve_labeled(
    run: &Run,
    (body, motion): (&Brep, &Motion),
    carve: &Carve,
    (resolution, most): (f64, usize),
    label: &(dyn Fn(&Carve, &Fine, f64) -> Label + Sync),
) -> Result<Option<(Outcome, Vec<Label>)>> {
    let depth = carve.depth_for(resolution);
    let room = Room::new(depth, most);
    let mut out = carve.empty(depth);
    let mut cells: Cells = vec![([0, 0, 0], vec![carve.span])];
    let mut level = 0;
    let hands = std::thread::available_parallelism().map_or(1, |n| n.get());
    while level <= depth && !cells.is_empty() && cells.len() < SHARE * hands {
        run.poll()?;
        cells = carve.descend(cells, level, level + 1, (depth, &room), &mut out);
        level += 1;
    }
    // Each thread takes the next cell none has taken, and carves and labels all within it.
    let next = AtomicUsize::new(0);
    let parts = Mutex::new(Vec::new());
    let work = |carve: &Carve| {
        while !run.is_canceled() {
            let i = next.fetch_add(1, Ordering::Relaxed);
            let Some(cell) = cells.get(i) else { break };
            let mut part = carve.empty(depth);
            carve.descend(
                vec![cell.clone()],
                level,
                depth + 1,
                (depth, &room),
                &mut part,
            );
            if room.is_full() {
                return;
            }
            let mut labels = Vec::new();
            for f in &part.fine {
                if run.is_canceled() {
                    return;
                }
                labels.push(label(carve, f, part.radius));
            }
            let mut parts = parts.lock().unwrap_or_else(PoisonError::into_inner);
            parts.push((part, labels));
        }
    };
    threads::spread(cells.len().max(1), || {
        if let Some(own) = Carve::new(body, motion) {
            work(&own);
        }
    });
    // What no thread took, where none could make a carve of its own.
    work(carve);
    run.poll()?;
    if room.is_full() {
        return Ok(None);
    }
    let mut walls: Vec<(Fine, Label)> = (std::mem::take(&mut out.fine).into_iter())
        .map(|f| {
            let own = label(carve, &f, out.radius);
            (f, own)
        })
        .collect();
    for (part, labels) in parts.into_inner().unwrap_or_else(PoisonError::into_inner) {
        for (l, p) in out.levels.iter_mut().zip(&part.levels) {
            l.join(p);
        }
        out.settled.extend(part.settled);
        walls.extend(part.fine.into_iter().zip(labels));
    }
    out.settled.sort_unstable();
    walls.sort_unstable_by_key(|w| w.0.ijk);
    // Summed in the cells' order, so that they round alike however the cells were dealt.
    let volume = |level: usize| (carve.size / (1u64 << level) as f64).powi(3);
    let removed = |s: &&(usize, [i64; 3], bool)| s.2;
    out.removed_volume = out
        .settled
        .iter()
        .filter(removed)
        .map(|s| volume(s.0))
        .sum();
    out.wall_volume = walls.len() as f64 * volume(depth);
    let labels;
    (out.fine, labels) = walls.into_iter().unzip();
    Ok(Some((out, labels)))
}
