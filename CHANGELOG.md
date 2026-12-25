# Changelog

## Unreleased

Sweeping a body with free-form faces along a motion whose velocity changes
on the body no longer refuses a spline face as possibly singular, or runs
without end, where its grazing curves fold: the grazing set is read in
parts, each along whichever of the face's two parameters or the instant it
is steepest in, so curves that are born, end or meet during the motion are
followed. Parts end at knots where the face's derivatives jump.
`Motion::Translate` carries a swept body along any curve without turning it,
so every point of it traces a copy of the path; after turns, in
`Motion::Then`, it moves the point they turn about.
Sweeping a body by carving no longer takes the size of its cells from the
body's narrowest edge where that asks for more cells than can be held: a
body with a sliver edge, or one thin all over, is carved in cells sized for
its wider features, its narrower edges are read along the motion, and the
solid has to hold what is read of them. A carve stops at its limit on cells
while they are made.

Sweeping a body by carving takes the smooth edges of rounds as they are
built: tangent to within the tolerance directions along surfaces are
told apart by, no longer to rounding, and along an ellipse or a spline
as well as a line or a circle. Edges on ellipses and on splines that
close on themselves now sweep their own sheets there too.

A fillet beside a pocket, a slot or a post is refused where it would run
straight on past a rim its ball should ride, and no longer puts a roof over
the pocket or cuts under the post (#1049).

A short edge of a carved sweep that runs from a swallowtail's tip to a
corner standing within the tolerance off its sheet is drawn on its face
no nearer the sheet than its ends are, so the face's border no longer
turns back across itself there, and a seam round a near miss is taken
where it runs as one edge with no crease.
`sweep::solid` refuses a sweep of a body that is not convex, moved by two
turns at once or along a path, as soon as carving it has failed. It went on to
unite what each face sweeps, which took minutes and built none of the sweeps
known to fail so. A body or a motion carving does not take is still built that
way.

A shallow cylinder cut can be fitted where both parameter lines of
a spline patch run nearly along the cut (#1043).

Imprinting again pairs two rational spline faces of one cylinder written
from different angles, whose parameters follow each other by a Möbius
map, and no longer widens the guard of a projected trim past its ends
where the trim's parameter runs unevenly across the face (#1039).

`boolean::imprint_within` imprints parts modelled separately whose faces meant
to touch lie up to a contact tolerance apart, each a fit of its own. A face
within the tolerance of its mate's surface is laid on it, its edges keeping
their distance from it as local tolerances. The distance is bounded over the
whole face, and a face not shown to lie within the tolerance is refused. Faces
that touch through one another take one surface. A face spanning two faces of
its mate, or staggered from its mate, is first cut along its mate's outline.
`Glue::Off` is refused with a tolerance (#999).

Rounding a leaning rod's foot across a wall and a cylindrical deck
keeps the round's contact with the deck as the radius varies (#1045).

Uniting a thin pushed ring with a stepped shaft keeps the seam and
rim of the inner wall separate where they nearly touch (#1041).

Intersecting a torus with a swept spline wall can find their tangent
parallel even when the starting points lie on other branches (#1034).

Short steps along a spline edge on a cylinder, or another surface with an axis,
skip the exact angle test, as those along a line or a conic do. Drilling 36
cross holes in a rod takes about 60% of the work (#1033).

Two spline surfaces meeting along separate curves near a saddle no
longer join those curves where the gap is smallest (#1029).

Intersections of a cylinder and a spline patch start their walks on the
patch in either operand order (#1022).

Fitting a cylinder cut can follow the curved branch when the first
point lies just beyond a saddle on a spline patch (#1026).

`overlap` and `meeting` find a solid whole inside another wherever it lies. A
ray out through an edge or a corner of the outer one's mesh was counted twice, so
some were called apart, and some in a void were called held. For the same reason
`swept_contact` could pass over a wall when its ray touched an edge (#1024).

Imprinting crosses the edges of each pair of contact faces, where one edge is a
spline, and locates the pieces that may cut a face across where the face's
surface is not analytic, ahead on several threads, from copies of the curves
and frozen copies of the faces, with the same result as on one thread (#982).

Where a cylinder touches the end of a spline patch, a tight cluster of
points no longer makes a cut turn back and lose its end (#1008).

Checking a solid searches where its edges meet a surface of revolution, an
extrusion or a ruled surface on several threads, as it searches spline faces,
with the same result on any number of threads. The check that ends an imprint of
a torus cut into sectors from a spline profile no longer runs those searches one
by one (#982).

Fitting the intersection of two spline patches checks for drift across
the curve where the patches cross at a shallow angle (#1021).

`face_area` and `volume` keep a trim loop closed when a short edge runs
close to a side of a spline patch but ends off it in parameters (#978).

`face_area` and `volume` close the gap from a spline trim to its vertex
near a fold when the whole step stays within the linear tolerance, even
where it crosses a knot of the surface (#1014).

When a tolerant STEP read replaces an edge's curve between two faces,
it no longer uses the old curve's pcurves with the new parameter (#993).

`draw::scene` and `draw::hidden_lines` draw the outline of a spline face where
it runs along a crease in the face, as on a lofted tube seen square to its plane
of symmetry or a loft over a spline with a corner in it. It was left out (#974).

`boolean::split_faces` cuts chosen faces of a solid where a sheet or another
solid meets them and leaves the solid whole, so a later operation can work on
part of a face. Each piece keeps its face's names, and faces not listed are not
cut. It returns `SplitFaces`: the solid, and the input face each of its faces
comes from (#665).

Face integrals account for a short stretch held to a spline side even
when the end of the trim's parameter table rounds just inside it (#979).

A shallow cut along the edge of a spline patch can continue from
the other patch when the predicted step leaves the first (#1005).

At a tangent end shared by a cylinder and a spline patch, fitting
the intersection keeps closely spaced points on the curved arm
instead of swinging onto the other arm (#1016).
`sweep::solid` sweeps a drum, a cone or a chamfered drum along a slide, a turn
or a screw however close its seam lies to the line the motion grazes it along:
the seam is turned off that line first, and where that sweep is refused the
body is tried as it is drawn. It was refused from about 1e-10 mm to 3e-4 mm
off. A pointed cone whose seam lay within about 0.01 radians of that line, and
a ball grazed near its poles, could lose a sliver of the sweep, or all of it,
without an error. A seam that a notch holds, or that a hole through the drum
keeps from being turned, is slid the hair onto the line instead.

An intersection walk stops at the slit of a spline wall that nearly
closes, even when the slit is narrower than a step (#1017).

Tracing the intersection of a swept spline and a cylinder now keeps
nearby branches separate where they run together in space but in
opposite directions on the spline. A ring torus grazing a spline
along a parallel returns that tangent arc (#874).

A stalled intersection trace no longer jumps to a spline boundary
across a reversal of the intersection tangent (#874).

A spline ending tangentially along a cylinder now keeps the shared
boundary while tracing separate crossings of the same surfaces (#958).

`check` reports an elliptical edge whose image jumps between sides of
a circular extrusion without reaching its outline (#935).

Two polynomial spline faces that cross along a common side with the
same parameter can keep the full side through an isolated tangency (#977).

Tracing from a cusp on a folded spline follows both arms without
skipping a nearby second cusp (#976).

A shallow intersection reaching a spline boundary can now end on its
known tangent vertex instead of missing it after the walk stalls (#967).

Fitting the intersection of two spline patches can follow a curved
boundary where a chord leaves the patches (#960).

Moving a face keeps an unchanged spline edge's image on a neighbouring
nonperiodic face when the rest of its loop is rebuilt (#1011).

Where a cylinder and a spline patch meet at a known saddle, a trace
can end on the crossing instead of changing branches in one step (#1007).

Merging grazing meetings on an edge keeps the adjoining pieces joined,
so a ring touching a splined bore retains its full seam and volume (#930).

Two spline patches can meet tangentially along one patch's boundary
and cross elsewhere even when their knot spans differ (#962).

Tracing a shared line along a spline boundary keeps distinct crossings
apart whichever surface is first (#983).

When the faces around a contact edge cannot be ordered at a thin tip,
the two face fans at its other end can settle the pairing (#964).

Fitting a shallow plane cut across parallel spline rulings follows
the plane's intersection with the rulings (#1001).

A face that returns along a radial edge can keep a spline image
instead of projecting both uses onto one sheet (#1010).

When merging nearby splits on a curve widens a vertex, the Boolean
now checks whether it covers another neighbouring split (#952).

Coincident edges can keep a spline trim that reaches past the last
knot, where replacing it by projection left an open loop (#972).

`sheet::from_piece` makes a sheet of one face from a `sew::Piece`, so a caller
with a surface of its own, such as a B-spline fitted to measured points, can
have a face of it. A loop more than the linear tolerance off the surface is
refused as invalid. `sew::sew` refuses a piece with no loop as invalid too,
where it panicked (#666).

`mesh::tessellate_faces` meshes some of a body's faces, for a viewer zoomed in
on a few faces of a large body. It needs no sheet of them, so it also takes
faces that meet at an edge more than two faces use, and each face has the
triangles `mesh::tessellate` gives it (#937).

Cutting a spline face keeps the two sides distinct beside a pinch,
including where a short edge ends between different faces (#931).

A Boolean cut away from a thin tip keeps its two edges distinct
instead of folding them into one edge with four uses (#951).

Beside a spline fold, a cut can join two images within the vertex's
own tolerance, including on a rational patch (#985).

A nearby sheet whose projection misses an edge no longer counts as
a second image of the edge at a fold (#968).

The fold search can separate long spline strips lying side by side
even when their bounding boxes overlap (#1002).

An edge projected from a spline fold can leave the domain side into
the face, keeping the area and volume of a solid read from STEP (#994).

When projection stalls beside a spline fold, the STEP reader also checks
the file's image on the bounded patch before replacing an edge (#997).

`edit::offset` can shrink a block with rounded edges and a shallow blind
bore even when the round's slab cannot be built (#902).

`edit::move_faces_by` can translate a through bore into an open notch
where it crosses the outside wall (#907).

A shaft shoulder moved into a coaxial round groove trims the groove
as the cylindrical land disappears (#914).

The search for self-crossings along a spline's boundary can follow the
edge in the surface parameters beside a fold, as on a worm thread (#932).
It also recognizes a separately fitted spline edge that follows the
boundary within tolerance, even with different knots or direction.
Beside a cusp the search follows the two sides of the fold until their
bounds separate even where their parameter boxes are no longer neighbours.

The validity check can prove that a short edge leaves a spline fold
at its endpoint without thousands of nearest-point searches (#950).

Checking for a crossing under a fitted intersection or a polynomial
spline side uses its spans to rule out separated patches near a fold (#965).

`boolean::imprint` proves two copies of one spline profile lie on each other
when the profile has many knots and lies far from the origin, as neighbouring
layers revolved from one profile write it. The rounding allowed for their
control nets grew with the square of the coordinates and passed the tolerance.
They have been refused since 2.6.0 (#924).

`boolean::imprint` proves a revolved or extruded spline face lies on its twin
when the face covers its whole profile. The bands guarding its curved trims
reach past the profile's ends, where the face has no points, and the twin was
refused for not reaching there. Such faces have been refused since 2.6.0 (#924).

A boolean can now cut a flat floor within the tolerance of a hole's rim where
the rim turns back on a shallow bore. The floor's curve on the bore was not cut
where it leaves the bore's face into the hole, and the cut failed with edges
used by one face (#891).

Projection onto a circular extrusion uses its elliptical outline along
the rulings, keeping the two sides of a thin oblique slot end distinct
when cutting a plate (#934, #935).

`boolean::imprint` proves a face of a surface of revolution lies on a spline
surface that writes the same turn as rational quadratic arcs at knots of its
own, as revolved faces are often written in files, either way round. The turn
was written at other knots and the two could not be compared. A spline face
over its whole domain is also proven on its twin: the bands guarding its curved
trims reach past the domain, where it has no points, and were taken as part of
it. Such pairs have been refused since 2.6.0 (#924).

Revolving an arc tangent to the axis now keeps the pole of a horn torus
when placing the sketch away from the origin, including in STEP (#897).

The STEP reader again refuses undefined spline names such as
`UNIFORM_B_SPLINE_SURFACE` as unsupported, as it did before #391. The STEP
name for that surface is `UNIFORM_SURFACE` (#900).

An inward shell of a prolate spheroid now trims the folded ends of its
cavity at the axis beyond the tips' radius of curvature (#912).

Growing a solid past the height of a cylindrical post clips the round
about its original rim where it meets the grown base (#896).

A variable round can end on a sphere centered at the apex of its
rolling cone, which clips the contact lines (#916).

`draw::scene` and `draw::hidden_lines` cut an edge where the outline of a
curved face beside it ends on it. The outline could stop beside the edge, and
the edge, such as the rim of a coped post, was then drawn hidden or visible
well past the point where it turns away from the viewer (#892).

`draw::scene` and `draw::hidden_lines` also cut an edge or an outline where
it crosses itself in the drawing. The far part of a coped post's rim, which
passes behind the near part, was drawn visible past that crossing (#917).

`draw::scene` and `draw::hidden_lines` cut an edge or an outline each time it
passes over the end of another in the drawing, not just once. A hole's rim seen
edge on, half covered by a disc, was drawn visible under the disc on one of its
two halves, or hidden past it (#893).

`sew::sew` matches circular boundaries whose pieces put their seams
at different angles (#903).

Booleans can retry a failed cylinder crossing without redundant
rational arc joins and with free seams away from the crossing (#911).

`sweep::helix` no longer leaves a vanishingly short edge when a pipe
ends just past a whole turn (#901).

A disk swept along a smooth closed path now shares its seam instead of
leaving coincident end caps, even when the frame returns rotated (#915).

Thickening a surface of revolution keeps its circular parallels exact,
so the ruled rims can be written to STEP (#913).

Meshing a long thread is faster. Each step along a spline edge on a cylinder,
or another surface with an axis, read all of the edge's control points, so the
time grew with the square of the number of turns (#936).

Writing a STEP file works out each pcurve on an open spline face once, not up to
three times, and a finer fit of one keeps the points it has. A threaded rod takes
about a third of the work. The last digits of a fitted pcurve, and of a spline
face's net, which is cut to its pcurves, can change (#1020).

## 2.6.1

A boolean can now cut a pin whose flat floor meets the crease on a lofted
bore's top in a sharp V; it failed with edges used by one face. A curve that
ends on a spline face's crease could be fitted there to the direction of the far
side, and now runs along its own (#868).

Filleting every edge of a convex polyhedron can now round away a face,
including a clipped corner or the top of a tapered block (#883).

`edit::shell` can hollow a nearly complete ball at its flat cut when the
inner sphere lies entirely below the cut and the opening seals (#881).

`edit::offset` can shrink a shallow blind bore even when the remaining web
is too thin to classify the overlapping slabs of the cut (#882).

`edit::offset` shrinking a solid past the depth of a blind bore keeps the
round centered on the bore's original floor edge and clips it at the new
top. A shallow bore could come out too wide (#877).

`loft::loft_developable` accepts equal circles on perpendicular planes
with distinct centers on their common line less than a diameter apart.
This includes the oloid (#888).

`measure::volume` keeps more digits for a thin pipe swept along a helix.
Evaluating the derivatives across a tiny section far from the origin could
lose enough precision to shift the volume by several parts per million (#878).

`edit::offset` can grow a Meissner body, opening the poles of its spindle
patches into arcs on the new spherical corners (#887).

## 2.6.0

`step::write`, `step::write_with` and `step::write_faces` write an arena of
sheets, whose shells are in no solid, as one part's surface model: a
`SHELL_BASED_SURFACE_MODEL` under a `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, an
`OPEN_SHELL` for each sheet with a boundary and a `CLOSED_SHELL` for each
without. `step::write_assembly` and `step::write_assembly_with` write a part of
sheets the same way, its colour styling the surface model. Any sheet was refused
before. An arena of solids and sheets is still refused, and `step::read` reads
solids alone, as before (#775).

`Brep::set_face_names` is public. It replaces the names of one face, given by
its id, so faces that carry the same names, or none, can be named apart.
`Brep::rename_faces` can't do that, since its closure sees a name and not the
face (#770).

`step::Import` has `edge_sources` and `vertex_sources` beside `face_sources`:
the `EDGE_CURVE`s each edge was read from, each a `step::EdgeSource` with its
id and whether the edge runs against it, from its `edge_end` to its
`edge_start`, and the `VERTEX_POINT`s each vertex was read from. An edge or
vertex the read joins from the two sides of a contact lists both, the kept one
first, and both halves of an edge it splits list it. An edge or vertex the read
makes, such as a seam or a pole, has none. Like `face_sources`, the ids name
instances in the file read only: the same solid written again may number them
otherwise.
`Import::body_copy` copies one body into a `step::BodyCopy` that gives, by the
copy's ids, the import's id of each face, edge and vertex it copies, so each of
the import's tables by id reads through it (#772).

`step::Body` has `material`, a `step::Material` with an `id` and a `name`: the
material of the product whose shape holds the solid. It is read from a
representation named `material name` of a property of the product's definition
or of its shape. The descriptive item's name is the `id` and its description the
`name`; where one of the two is empty, both are the other (#562).

`step::read` reads a face that is the whole of a ring torus, or of a profile
turned a whole turn that closes on itself or has both ends on the axis, when the
file bounds it by a vertex loop alone. It gives the face the seams the kernel
makes for it. Such a face was refused as one without bounds before (#800).

`sweep::solid` carves a sweep it cannot build from the faces the body's own
faces and edges sweep: cells say which of them form the wall where, and the
faces are built on their exact sheets and held against every cell. A body that
is not convex, such as a slotted rod or a block with a hole through it, moved
by two turns at once, gives a solid in some seconds; such a sweep was refused
before, or ran for minutes. Such a body is carved first where parts of its
sweep would have to be united, so the faces of a sweep that was built before
may be split at other places. A refusal says why neither way gave a solid.

`sweep::solid` measures a body once where it asks, face by face and instant by
instant, whether the motion keeps a face in its own surface. It boxed the
whole body anew for each face at each instant, which on a body of a thousand
spline faces was most of the time its sweep took to start.

`sweep::solid` finds where a spline face grazes its sweep far sooner where the
face slides nearly along itself, as a worm thread turned about its axis does.
The search for the face's grazing curves as a graph runs along both of its
parameters side by side and takes the first proved, bounds the rate to the
second order in the motion, and halves a box along the motion where that is
what loosens the bound. A hob thread that took three minutes to search takes
under two seconds. The search also reads the motion's twist once for each
stretch of instants its boxes share and measures each polynomial once a box,
which more than halves the time of a search that opens millions of boxes. An
extruded spline face keeps its exact grazing curves wherever they are a graph
along its rulings, as before, however soon the other graph is proved.

A face turned from a spline whose parameter runs into the thousands, as one
parametrised by its length in mm does, is boxed whole. Its box held only its
edges, so a STEP read refused a void inside such a shell as lying outside it,
and a difference refused or dropped one (#802).

`sweep::solid` sweeps a body with a torus, sphere, spline or extruded spline face
along `Motion::Along` an open spline path. It refused every such sweep before,
naming a motion along a path whose velocity has no bound. A torus standing so
that it grazes along one whole meridian for the whole motion is still refused.

`sweep::solid` sweeps a right prism whose motion only turns it about lines
along its axis, at one rate that is not zero, and slides it across the axis, as
the prism over the flat region its outline passes through, whether the outline
is convex or not. A plus-shaped cutter turning in mesh with a wheel gave a
solid that passed through itself; a square on a planet carrier took seven
seconds and now takes a tenth of one.

`sweep::solid` fits the face an edge sweeps exactly along the edge where the
edge's curve is a spline, rational or not, or the crossing of two surfaces: the
face keeps the curve's own knots and weights. Such a sweep could fail with a
swept surface's fit not reaching its tolerance.

`sweep::solid` sweeps a ball along a motion that turns the way its center moves,
read in the ball itself, by more than its axis can stay clear of: the motion is
cut into stretches and the ball is swept over each with its axis along the way
the center moves there. Such a sweep was refused before, naming a sphere whose
grazing circle runs over a pole.

`sweep::solid` reads each grazing curve of a spline face on its own where the
face has several that run the same way, as a thread's flank that winds more
than once round the motion's axis has. They were read as one curve that jumped
from one to the other, and the sweep failed with a swept surface's fit not
reaching its tolerance. A curve is also carried on smoothly past where its face
holds it, where the surface fitted to its sweep reaches past the face, and a
grazing curve that crosses a sharp corner of a face is traced across it.

`step::read` reads a ball with a hole in its side, such as a flat cut or a bite
taken out by another ball, when the file marks a pole with a vertex loop. It is
the whole sphere less its holes. It was read as a cap closing on that pole
before, and refused (#804).

`measure::face_volume` gives a face's share of its solid's volume about a
point the caller chooses: the signed volume of the cone from that point over
the face. Over a closed shell the shares sum to its volume, whatever the point
(#811).

`boolean::imprint` imprints two faces that lie on each other wherever either
covers the other, though neither lies wholly on the other's surface, as spline
patches cut from one surface with staggered windows. They were refused before
(#807).

`boolean::imprint` tries the pairs of faces that may lie on each other, and
checks the parts it returns, on as many threads as the machine offers, with the
same result on any number. It ran on the calling thread alone before (#809).

`step::read` heals edges on surfaces of revolution several times faster, with
the same result. A projection onto such a surface sampled its whole curve again
for each point, and placed every sample on the surface to find the nearest. The
samples are now read once for all the points a healed edge projects onto its two
faces, and only those that may be the nearest are placed on the surface. A
21-solid assembly of sectors cut from revolved spline profiles reads in 4.6 s
instead of 21 s, and in 46 CPU seconds instead of 274 (#810).

`draw::scene` and `draw::hidden_lines` draw the outlines of ruled and spline
faces from any view, and of a face turned about an axis seen off that axis and
off square to it. They drew none before. A ruling along which the line of sight
grazes a ruled face is drawn as a line, and its piece gives that line as its
`curve`. The other new outlines give none, as a ring torus's seen obliquely
does. They fail with `Error::Numerical` on a ruled face whose ends share no one
parameter, as a line ruled to a circle, and on a turned face seen so whose
meridian can't be cut at its knots, as past a spline's end. Both were drawn
before, without an outline. `ctx::draw::scene` can cancel the search for a
spline face's outline, which fails with `Error::Numerical` where its finest
pieces leave a point of it unresolved (#773).

`sheet::along_curve` sweeps an open or closed run of named segments along a
curve, as `sweep::along_curve_with` sweeps a profile and under its rules for the
sketch, frame, twist and scale, and returns the walls as a sheet without caps.
The run is checked and named as in `sheet::extrude`, and each face fronts along
its segment's tangent crossed with the sketch normal, carried along the path. On
a straight untwisted path square to the sketch it is `sheet::extrude` (#771).

`sheet::loft` lofts a sheet between runs of 3D spans, as `sheet::fill` takes
them, ruled or smooth as `loft::loft` builds its sides. The runs are all open or
all closed, pair span to span from their first span, and span `i` gives face `i`,
named `side`. Each span is followed as given, nothing is turned, and each face
fronts along its run's direction crossed with the direction across the runs.
Runs of different counts are refused as unsupported (#771).

`loft::loft_with` takes `EndCondition::Tangent`, an end whose sides leave the
section along the faces beside it. Its `TangentEnd` holds one list of surfaces
for each loop of the section's profile, in the profile's order, with one surface
for each segment of the loop: a plane, cylinder, cone or sphere. Along a
segment the sides leave square to it in its surface's tangent plane, and at a
vertex along the line where the two surfaces meet, so a loft from a face of a
solid, given the surfaces of the faces across that face's edges, continues them
with no crease. That the sides leave within the angular tolerance of each
surface's tangent plane is proved over every knot span, not only checked at
points. A tangent end beside any other surface is refused as unsupported (#774).

## 2.5.0

`boolean::imprint` takes `Glue::Partial` and `Glue::Full`, the caller's promise
that the parts share no material, which skips the test for it. `Glue::Partial`
gives the contacts `Glue::Off` gives. `Glue::Full` gives only those where two
faces lie on each other whole, and cuts no face. A false promise is not detected,
but faces of two parts that share material lying on the same stretch of a third
are still an error (#454).

Chamfers follow the intersection of two cylinders or cones across a seam.
Fillets and chamfers can run past short spline spans, but not past a corner
where a closed spline meets itself (#734, #736, #731, #716).

Fillets can cross both ends of an earlier round, meet across the flats of
a double-D rim, and fill a groove where a straight wall meets a round post
(#755, #717, #753).

`move_faces_by` can move an end inward into a bore that splits the end in
two. `offset_faces` can move a spline wall with a rounded rim (#726, #721).

Booleans find both rays of intersection of two transverse cones that
share an apex (#728).

Nearest-point searches on spline surfaces use fewer temporary arrays when
bounding the distance and subdividing patches (#690).

Growing a shallow blind bore until its floor rises past the rim keeps the
round centred on the original rim and trims it at the raised floor (#687,
#686).

Growing a blind bore shut on a supporting plane no longer requests slabs
of unrelated corner rounds (#685).

## 2.4.0

`boolean::imprint` cuts the faces of separate parts where they lie on each
other, keeping each part a solid of its own, and `ctx::boolean::imprint` is its
twin under a context. It returns `Imprinted`: one arena per part, the input face
each output face comes from, and each `Contact` with its paired edges, so the
two faces of a contact share curves and end points. `Glue::Off` is the only mode,
and refuses parts that share material. Planar, cylindrical, conical, spherical
and toroidal contacts, and swept and spline faces that lie on each other, are
imprinted.

`loft_with` takes `EndCondition::Natural`, a natural cubic end with no tangent
given, and `LoftOptions::parameters`, the parameter of each section along the
loft, strictly increasing.

`fillet_with` builds `RimOther::Extend`, which runs a round's face on past a rim
and limits it to the side of the face beyond, and `FilletOptions::keep`,
`Fallback::Refuse` and `Law::Cubic`. `chamfer_with` builds `Corner::Point`,
`Corner::Flat` and `Measure::AlongFace`. These returned
`Error::Unsupported` in 2.3.1.

A fillet can continue down the tangent crease of two earlier rounds, and a
straight fillet or chamfer that ends on a spline wall is trimmed on that wall.

`offset` can grow a blind bore shut in thin stock and in blocks whose
outer rounds nearly meet, keeping the dimple where its depth exceeds
the linear tolerance.

A rolling-ball fillet can now cross onto a tangent face and back
between two scan points when fitting finds the short contact.

Chamfers and fillets that share a face can now meet across a concave edge
between walls that are not both planes, such as a block's side against a
cylinder's wall. The two blends meet along the curve where their surfaces
cross, where both reach that edge at one point. Where they reach it at
different points the call returns `Error::Unsupported`.

`offset_faces` can move a planar end inward across a hole in a perpendicular
wall, opening the hole into a notch. Both pieces of a split end keep its names.

A straight chamfer or constant-radius fillet along a flat face's outer
edge can now cross a hole in that face. The hole's walls trim the blend.

`fillet_with` accepts `Radius::Piecewise` for circular sections square
to an edge, with the radius varying linearly between points on it. The
points may lie along a straight edge with square ends or around a closed
planar rim with upright walls, including pockets, convex rims and boss
bases. The radius stays constant along each circular arc.

Offsets of polynomial spline surfaces can now use degree six along a
cubic direction that would otherwise need many subdivisions. The fit
keeps the original knot breaks and the same distance tolerance.

A boolean between a loft face and a surface whose intersection with it passes just
past the end of the loft surface's run-on, and back, no longer fails with "intersection
point did not converge": the branch now ends on the run-on's edge.

A floor fillet that runs past the axis of a drafted corner between tangent
plane walls now closes with a patch tangent to the cone and both straight
fillets. This works on the pocket and on the solid used to cut it.

`fillet` and `fillet_with` at the defaults give a different solid than 2.3.1 where two
rounds meet across a sharp edge of the other convexity. The rounds now meet in a miter,
the corner users more commonly expect. Rounding both edges in one call then gives the
same solid as rounding them one after the other. For the swept corner use
`FilletOptions::default().corner_other(CornerOther::Sweep)` with a constant circular fillet.

Fillets and chamfers have `corner_other` and `corner_same` settings, both defaulting
to `Miter`. A swept chamfer corner returns `Error::Unsupported`.

At a short free edge a chamfer now extends to the miter instead of stopping square
at the upright. Fillets and chamfers can now return `Error::Unsupported` where
the miter runs off the shared face or over a hole. The extra corner region is
checked on planes and spheres, including circular edges and unequal wall drafts,
when both strips stay on their faces. This check does not cover a shared cylinder,
cone or torus, or strips running onto another face.
A miter at a cylindrical wall can also refuse if another end
in the same connected group cannot be sewn. Separate groups can still use cutting tools.

`corner_other` also applies at a kink at or below the chain angle, whether one edge
or both were picked. On a short bowed rim the miter can be cut separately from the
round that ends on the toe.

`draft` and `draft_faces` now draft the wall of a full elliptic extrusion
along its axis about a square neutral plane. The two ruled spline faces
follow the ellipse's normal offsets and retain the original wall's names.
