# Changelog

## Unreleased

`step::Body` has `material`, a `step::Material` with an `id` and a `name`: the
material of the product whose shape holds the solid. It is read from a
representation named `material name` of a property of the product's definition
or of its shape. The descriptive item's name is the `id` and its description the
`name`; where one of the two is empty, both are the other (#562).

`step::read` reads a face that is the whole of a ring torus, or of a profile
turned a whole turn that closes on itself or has both ends on the axis, when the
file bounds it by a vertex loop alone. It gives the face the seams the kernel
makes for it. Such a face was refused as one without bounds before (#800).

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

`sweep::solid` fits the face an edge sweeps exactly along the edge where the
edge's curve is a spline, rational or not, or the crossing of two surfaces: the
face keeps the curve's own knots and weights. Such a sweep could fail with a
swept surface's fit not reaching its tolerance.

`sweep::solid` sweeps a ball along a motion that turns the way its center moves,
read in the ball itself, by more than its axis can stay clear of: the motion is
cut into stretches and the ball is swept over each with its axis along the way
the center moves there. Such a sweep was refused before, naming a sphere whose
grazing circle runs over a pole.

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
