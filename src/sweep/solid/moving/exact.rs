//! The exact sheets a moving body's swept solid is bounded by, each kept as its own map rather than
//! a fitted surface: a face's grazing curve carried over the motion, an edge carried over it, and
//! each face where the body stands at the motion's two ends ([`ExactSheet`]).

use super::super::trim::sheets::{ExactSheet, Owner, SheetMap, spline::Boxes};
use super::charmap::{CharMap, ClosedForm};
use super::{Ctx, Face, Graph, Span, funnel, held, parts, pole, ruled, stills, whole};
use crate::{
    Error, Result,
    ctx::Ctx as Run,
    geom::{Curve, Surface},
    math::Vec2,
    sweep::solid::motion::Motion,
    topo::Brep,
};

/// The exact sheets of `body` carried by `motion` over the whole of it: for each face its grazing
/// curves, in closed form or solved in the boxes they are proved in, and its places at the two
/// ends; for each edge its path. A face the motion holds in its own surface throughout has one
/// place, the start's: its surface stands there at every instant. `None` where a face's curves are
/// not read.
pub(in crate::sweep::solid) fn all_sheets(
    body: &Brep,
    motion: &Motion,
) -> Result<Option<Vec<ExactSheet>>> {
    sheets(body, motion, true)
}

/// The grazing sheets of a spline face, or an extrusion's, solved in the boxes of its funnel; `None`
/// for a face whose curves are read in closed form. An extrusion's curves have one as graphs over
/// its curve's parameter, but one that runs along the rulings is no such graph for long, and its
/// sheet runs off to infinity beside it: it is read over the rulings wherever the funnel is proved
/// a graph over them first.
fn solved(face: &Face, motion: &Motion, span: (f64, f64)) -> Result<Option<Vec<ExactSheet>>> {
    let own;
    let graph = match (&face.graph, &face.surface) {
        (Some(g), _) => g,
        (None, Surface::Extrusion(_)) => {
            let uv = (face.dom.lo, face.dom.hi);
            match funnel::solve_either(&Run::NONE, &face.surface, uv, motion, span, false) {
                Ok((0, funnel)) => {
                    let parts = parts(&funnel, &face.surface);
                    own = Graph {
                        along: 0,
                        funnel,
                        parts,
                    };
                    &own
                }
                Ok(_) | Err(Error::Unsupported(_)) => return Ok(None),
                Err(e) => return Err(e),
            }
        }
        _ => return Ok(None),
    };
    let (lo, hi) = (face.dom.lo, face.dom.hi);
    let range = if graph.along == 0 {
        (lo.y, hi.y)
    } else {
        (lo.x, hi.x)
    };
    let mut out = Vec::new();
    for rising in [true, false] {
        let own = graph.funnel.sheets.iter().filter(|s| s.rising == rising);
        let boxes = Boxes::parted(
            graph.along,
            rising,
            own.map(|s| (s.lo, s.hi)).collect(),
            ([lo.x, lo.y, span.0], [hi.x, hi.y, span.1]),
        );
        out.extend(boxes.into_iter().map(|boxes| ExactSheet {
            owner: Owner::Face(face.id),
            map: SheetMap::Graze {
                surface: face.surface.clone(),
                out: face.out,
                form: ClosedForm::Solved(boxes),
                still: None,
                over: None,
            },
            lo: Vec2::new(span.0, range.0),
            hi: Vec2::new(span.1, range.1),
            motion: motion.clone(),
        }));
    }
    Ok(Some(out))
}

/// The charts of the grazing curves of a cylinder's or a torus's face whole circles of which graze at
/// instants apart ([`pole`]); none where none do. A cylinder of which that is not told is read over its
/// circles as before.
fn round(face: &Face, motion: &Motion) -> Result<Option<Vec<pole::Chart>>> {
    let (lo, hi) = (face.dom.lo, face.dom.hi);
    match &face.surface {
        s @ Surface::Torus(_) => pole::charts(s, face.out, (lo.x, hi.x), motion),
        s @ Surface::Cylinder(_) => match pole::charts(s, face.out, (lo.y, hi.y), motion) {
            Err(Error::Unsupported(_)) => Ok(None),
            told => told,
        },
        _ => Ok(None),
    }
}

fn sheets(body: &Brep, motion: &Motion, all: bool) -> Result<Option<Vec<ExactSheet>>> {
    let sampled = stills(body, motion);
    if !all && !sampled.is_empty() {
        return Ok(None);
    }
    let span = Span {
        at: (0.0, 1.0),
        held: (false, false),
    };
    let ctx = Ctx::new(&Run::NONE, body, motion, span, None)?;
    let mut out = Vec::new();
    for f in 0..ctx.faces.len() {
        let face = &ctx.faces[f];
        for tau in [0.0, 1.0] {
            if all && face.still && tau == 1.0 {
                continue;
            }
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Cap {
                    surface: face.surface.clone(),
                    out: face.out,
                    tau,
                },
                lo: face.dom.lo,
                hi: face.dom.hi,
                motion: motion.clone(),
            });
        }
        if face.still {
            continue;
        }
        let still = match all
            .then(|| motion.stands(&face.surface, ctx.size))
            .flatten()
        {
            // One held at an end of the motion, or more than once, is not read.
            Some(at) => match at[..] {
                [] => None,
                [t] if t > 0.0 && t < 1.0 => Some(t),
                _ => return Ok(None),
            },
            None if all
                && (!matches!(face.surface, Surface::Nurbs(_) | Surface::Extrusion(_))
                    || (sampled.iter()).any(|&t| held(body, motion, ctx.size, face.id, t))) =>
            {
                return Ok(None);
            }
            None => None,
        };
        if let Some(tau) = still {
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Cap {
                    surface: face.surface.clone(),
                    out: face.out,
                    tau,
                },
                lo: face.dom.lo,
                hi: face.dom.hi,
                motion: motion.clone(),
            });
        }
        if all && let Some(solved) = solved(face, motion, span.at)? {
            out.extend(solved);
            continue;
        }
        if all && still.is_none() && ruled::apart(motion, &face.surface, ctx.size) {
            let (lo, hi) = (face.dom.lo, face.dom.hi);
            for (form, range) in [
                (ClosedForm::Circle, (lo.x, hi.x)),
                (ClosedForm::Ruling { minus: false }, (lo.y, hi.y)),
                (ClosedForm::Ruling { minus: true }, (lo.y, hi.y)),
            ] {
                out.push(ExactSheet {
                    owner: Owner::Face(face.id),
                    map: SheetMap::Graze {
                        surface: face.surface.clone(),
                        out: face.out,
                        form,
                        still,
                        over: None,
                    },
                    lo: Vec2::new(span.at.0, range.0),
                    hi: Vec2::new(span.at.1, range.1),
                    motion: motion.clone(),
                });
            }
            continue;
        }
        if all
            && still.is_none()
            && let Surface::Torus(t) = &face.surface
            && let Some(forms) = whole::meridians(t, (face.dom.lo.y, face.dom.hi.y), motion)
        {
            let range = (face.dom.lo.y, face.dom.hi.y);
            out.extend(forms.into_iter().map(|form| ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over: None,
                },
                lo: Vec2::new(span.at.0, range.0),
                hi: Vec2::new(span.at.1, range.1),
                motion: motion.clone(),
            }));
            continue;
        }
        if all
            && still.is_none()
            && let Some(charts) = round(face, motion)?
        {
            out.extend(charts.into_iter().map(|(form, over, (lo, hi))| ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over,
                },
                lo,
                hi,
                motion: motion.clone(),
            }));
            continue;
        }
        for map in CharMap::of(&ctx, f, still)? {
            if map.held_ends() {
                return Ok(None);
            }
            let Some(form) = map.closed_form() else {
                continue;
            };
            let range = match form {
                // The line's place `x` runs from its point nearest the face's middle, so no point
                // of the face lies farther along it than the farthest corner of the face's box.
                ClosedForm::Line { center } => {
                    let (lo, hi) = (face.dom.lo, face.dom.hi);
                    let reach = [lo, hi, Vec2::new(lo.x, hi.y), Vec2::new(hi.x, lo.y)]
                        .iter()
                        .map(|c| (*c - center).norm())
                        .fold(0.0, f64::max);
                    (-reach, reach)
                }
                _ => map.range(),
            };
            out.push(ExactSheet {
                owner: Owner::Face(face.id),
                map: SheetMap::Graze {
                    surface: face.surface.clone(),
                    out: face.out,
                    form,
                    still,
                    over: None,
                },
                lo: Vec2::new(span.at.0, range.0),
                hi: Vec2::new(span.at.1, range.1),
                motion: motion.clone(),
            });
        }
    }
    for edge in &ctx.edges {
        if !all && !matches!(edge.curve, Curve::Line(_) | Curve::Circle(_)) {
            continue;
        }
        let (t0, t1) = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        out.push(ExactSheet {
            owner: Owner::Edge(edge.id),
            map: SheetMap::Edge {
                curve: edge.curve.clone(),
            },
            lo: Vec2::new(span.at.0, t0),
            hi: Vec2::new(span.at.1, t1),
            motion: motion.clone(),
        });
    }
    Ok(Some(out))
}
