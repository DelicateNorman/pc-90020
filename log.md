# PC-90020 work log, 16 December 2026 UTC

11:40–11:43. Read #66, searched the entire submission history
and retrieved 1912.08172 and 2308.15526. Compared equations
(5)–(8),(10) of the former and (1)–(2) of the latter. Retained
the angle-weighted normals (including at rims) and the factor 15
on squared area gradients over dual areas. #66 explicitly separates
a constructive pair from the infimum question. No earlier solution
was listed. The site lists expert review.

11:43–11:44. Built a compact triangular lattice patch with one
face removed and staggered coaxial strips. A 30 by 10 stack with
near-parabolic radii gave B about 0.00309. A constant-normal
disk has energy -3000 and was beaten by an optimized field at
coupling 1 on that stack. But relaxing the entire disk field
produced about -3121, lower than this first catenoid. The space
of competing states is important. Checked a directional energy
gradient against a centered difference. Some radius profiles
violated diagonal-length feasibility (negative radicands).

11:44–11:46. Sought a full-mesh lower bound via projection of the
three weighted crosses on each face. Exploratory eigenvalue tests
suggested charging a near-symmetric Gram loss to the variance of
the squared director dots. A first coefficient box starting at
x=1/2 had negative coefficients, hence no certificate. Starting at
3/5 works: the smaller x range is dominated simultaneously in both
terms by an equilateral example at x=18/25. Compared the independent
bond minimum and preferred angle to 2104.14010, (3).

11:46–11:49. SLSQP on ring profiles, then L-BFGS-B on normalized
director coordinates from helical seeds. Alternated geometry
and director solves for the 20 by 15 candidate. Selected the
coupling-one sample. On the disk fixed the interior normals and
optimized the boundary (including the three hole sites). Scaled
the curved geometry by 1.000001 before rounding to the 1e-9
coordinate grid; unit-length active inequalities can be violated
in the floating-point search. The final geometry is tested anew.
Used the triangular lattice widths and a degree count to control
a whole class of planar competitors without fixing any rim director.

11:49–11:52. Reconstructed links, topology, sector metrics, local
normals and all energy terms in Arb. Separately used a dense
edge-weight representation, direct cotangents, a pair expansion of
the gradient norm and a reversed-edge determinant. LU evaluation
of a determinant failed on the parallel disk directors; explicit
determinant expansion resolves this. Gauge sign controls and 14
rejection cases pass. The relaxed boundary calculation needed an
extra saving at b=60; checking the chord count or a high-degree
boundary fan provides it. No claim for arbitrary interior tilts.

11:52–11:56. Wrote the embedding, perimeter, compact comparison,
triangle and infimum arguments; generated meshes.png directly from
the two integer data files. Independent coefficient reconstruction
via nodal values and trace powers: first used transformed degrees
instead of original degrees, caught by off-grid evaluation.
Corrected the interpolation degrees and reported both in the text.
Result: 8, 42 and 180 positive coefficients; remaining coefficients
zero. Matched positive minima and checked off-node evaluations.
Final PDF includes both degree columns.

11:56–12:00. Checked scope against #66, upper/lower signs, the
Euler count, vertex links, half-step angular orientation, energy
normalization, clipped bound cases and all four commands in
check_output.txt. Verified recorded software versions. No
claim of an unrestricted crossing or of a record.
