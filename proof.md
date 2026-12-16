# Two membrane witnesses and a sharp chiral bound on triangles

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
16 December 2026 / Partial solution to [Physics Commons PC-90020](https://github.com/OpenRSI-Foundation/physics-commons/issues/66)

Write $k=k_c$. Use the meshes, sectors, units and constants in
[Ding's proposal #66](https://github.com/OpenRSI-Foundation/physics-commons/issues/66).
In particular a disk is still an annulus, and **all** bonds,
including the rim, contribute to the director energy.

**Results.** We obtain the following constructive milestone,
restricted comparison and unrestricted lower bound.

1. For the two legal meshes in this submission, with their specified
   directors, the energy lines cross at
   $0.94351838<k_{\rm pair}<0.94351839$. At $k=1$ the
   catenoid beats the disk by more than 35 energy units.
2. On the entire interval $1\le k\le 9/2$ this *same catenoid*
   has strictly lower energy than **every** planar disk-sector
   triangulation with unit bonds and normal directors at the
   interior vertices. Boundary directors are completely free.
   The hole location and shape of the two rims are not fixed.
3. We give an exact single-triangle minimum of the sum of the three
   director bond energies. This improves the independent-bond
   relaxation for every $k>0$ and gives a lower bound on **all**
   three sector infima. Both crossing sets are closed relative to
   $(0,\infty)$; a positive finite first crossing occurs at a tie.

This does **not** prove that $k_{\rm pair}$, $1$, or any particular
coupling belongs to $K_{\rm two}$ or $K_{\rm all}$. The disk
competitors outside item 2 matter. In particular allowing the
interior directors to relax is a substantive change to that comparison.

## 1. Geometry and energy

For a directed edge let $e_{ij}=(r_j-r_i)/|r_j-r_i|$ and
$d_{ij}=u_i\cdot u_j$, where $u_i$ is a unit director.
We use the bond and tilt contributions
$$
 E_{ij}=2-6d_{ij}^2-4k\,d_{ij}(u_i\times u_j)\cdot e_{ij},
 \qquad E_i^{\rm tilt}=2(1-(u_i\cdot n_i)^2).
$$
These follow from [Ding, Pelcovits and Powers (2023), (1)–(2)](https://arxiv.org/pdf/2308.15526).
Their Fig. 2 and hysteresis discussion concern Monte Carlo shapes,
a different question from the sector infima here.

For the geometric terms see [the same authors (2020), (5)–(8) and (10)](https://arxiv.org/pdf/1912.08172).
Use the normalized sum of consistently oriented unit face normals
weighted by the corresponding corner angles. At each interior vertex let
$$
 w_{ij}=\tfrac12(\cot\alpha+\cot\beta),\qquad
 \sigma_i=\tfrac14\sum_j w_{ij}|r_i-r_j|^2,\qquad
 g_i=\sum_j w_{ij}(r_i-r_j),
$$
with the angles opposite the edge. Thus the bending contribution is
$15\sum_{i\ {\rm interior}}|g_i|^2/\sigma_i$.
The line energy is six times the sum of the two perimeters.

In fact $\sigma_i>0$ throughout the legal length box, even if some
cotangent weights are negative. For one incident face of area $A_f$,
let $a,b$ be squared lengths at $i$ and $c$ the squared opposite length.
Its contribution to $\sigma_i$ is
$$
                       \frac{(a+b)c-(a-b)^2}{32 A_f}.
$$
The numerator is increasing in $c$ and separately concave in $a,b$.
At $c=1$ the minimum over the corners $a,b\in\{1,1.73^2\}$
is positive: at a mixed corner it is $1.73^2(3-1.73^2)$.
The faces are nondegenerate since $1.73<2$.

### The two data files

Each JSON file contains three lists. The ordered triples in
`faces` index `sites` from zero. Each integer triple in
`directors` represents itself divided by its Euclidean norm.
The coordinate encodings are exact:

- In `disk.json`, $(a,b)$ means $(a+b/2,\sqrt3 b/2,0)$.
- In `cat.json`, $(r,j,h)$ means
  $10^{-9}(r\cos(j\pi/20),r\sin(j\pi/20),h)$.

`check.py` verifies distinct faces, edge incidence and opposite
orientations, vertex links, connectivity, two simple boundary cycles
and Euler characteristic zero. With orientability this gives genus
zero. The planar triangles are elementary faces of one unit lattice,
so no additional intersections are possible. Distinct lattice points
are at distance at least one. The removed face is one elementary
triangle. This disk has 60 rim vertices and asymmetry $9/10$.

The other data describe 15 successively higher rings, each a regular
20-gon, shifted by half a step relative to the preceding ring.
The checker tests this exact pattern and the connecting triangles.
To verify embedding, cut one strip at any strictly intermediate
height. Its edges crossing the slice run between pairs of rays with
azimuths differing by $\pi/20$. Each slice vertex lies strictly in
its own angular sector, one per sector in cyclic order. The recorded
faces connect consecutive slice vertices. The angle gaps are below
$\pi$, so the sides of the slice polygon lie in disjoint open
angular wedges except at their shared vertices. This rules out
intersections within the strip. At a ring height the only contacts
are those of the common polygon and its vertices. Different open
strips are separated by height.

Both rim centroids are on the axis. Their convex hull distance is
exactly the height difference, since the axial centers belong to
the hulls. The midpoint test is therefore a height test and the
radial distances are the stored radii. All 44,850 pair separations
and all bond caps on the curved mesh are checked independently
of the surface argument.

The table displays rounded values; the bounds used below are
checked by outward ball arithmetic (160 bits).

| Observable | Disk | Catenoid |
|:---|---:|---:|
| Faces / bonds / rim sites | 540 / 840 / 60 | 560 / 860 / 40 |
| Perimeter | 60 | 69.160960 |
| Asymmetry | 0.9 | 0 |
| Mean curvature statistic $B$ | 0 | 0.00517000 |
| Hull distance | 0 | 9.023170234 |
| Neck ratio | — | 0.655391 |
| Intercept | $-2956.139321$ | $-2365.687843$ |
| Slope | $-93.428815$ | $-719.226346$ |
| Energy at one | $-3049.568136$ | $-3084.914189$ |

There are 100 sites in the neck average. The exact ratio is below
$0.656$ and $B<0.00518$. The curved witness has energy below
$-3084.91$ at 1 and below $-5602$ at $9/2$. Its slope is more
negative than the disk's. Dividing the intercept difference by
the opposite slope difference gives the tie interval above.

![](meshes.png)

## 2. A comparison allowing arbitrary rim directors

Consider any planar, unit-bond mesh in the disk sector. All faces
are unit equilateral triangles and lie in one triangular lattice
by connectedness across edges. Write $b$ for the total number of
boundary vertices; there are $600-b$ faces and $900-b$ edges by
Euler's formula and edge incidence. The hole and exterior each
have at least three edges.

**Counting the boundary.** Let the outer loop have $n$ edges. In
axial lattice coordinates $(i,j)$ the widths $d_1,d_2,d_3$ of
$i,j,i+j$ on the loop have sum at most $n$: each coordinate varies
by at least twice its width along the loop, and each step contributes
two to total variation. Also $|d_1-d_2|\le d_3\le d_1+d_2$.
The area within the loop in these coordinates is at most
$$
 d_1d_2-\frac{(d_1+d_2-d_3)^2}{4}
 \ \le\ \frac{(d_1+d_2+d_3)^2}{12}\ \le\ \frac{n^2}{12}.
$$
Indeed intersect the bounding rectangle with a strip of width
$d_3$ in the sum coordinate. Centering the strip maximizes area
since the sum density is symmetric and unimodal (convolution of
two interval indicators). This removes two corner triangles; the
second inequality follows by summing squared width differences.
Each mesh triangle has axial area $1/2$ and the hole has area
at least $1/2$, by the integer shoelace formula. Thus
$(b-3)^2\ge n^2\ge6(601-b)$, so $b\ge60$.

**Director relaxation.** Fix normal directors up to sign at
every interior vertex. The fully normal energy is $-3600+10b$:
the bending vector vanishes at a planar six-star. Let $b+c$
be the number of edges with both ends on the boundary, including
$c$ additional chords. For each boundary vertex $i$, let $m_i$
count its interior neighbors. The interior degrees are six, so
the boundary degrees sum to $4b$ and
$\sum_i m_i=2b-2c$. In particular $0\le m_i\le4$.

Each rim-to-rim edge can lower the normal energy by at most
$f=\sqrt{9+4k^2}-3$, from minimizing
$6\sin^2\theta-4k|\cos\theta\sin\theta|$ over the mutual angle.
For the edges from one rim site to its $m$ interior neighbors,
combine the chiral terms before bounding them. The squared norm
of the sum of the corresponding unit bond vectors is at most
$$
                  d_m=0,1,3,4,3\quad(m=0,1,2,3,4),
$$
by taking subsets of the six lattice directions (or their
complements). Writing $\theta$ now for the site's tilt, the
site penalty together with these edge changes is bounded below by
$$
 (6m+2)\sin^2\theta-4k\sqrt{d_m}|\cos\theta\sin\theta|
 \ \ge -g_m,\quad
 g_m=\frac{\sqrt{(6m+2)^2+16 k^2 d_m}-(6m+2)}{2}.
$$
This uses no small-angle assumption.

Use $f\le F$ and $g_m\le G+(m-2)s$ with the following exact decimals.

| $k$ | $F$ | $G$ | $s$ |
|:---|---:|---:|---:|
| $1$ | 0.60556 | 0.81025 | 0.3381 |
| $9/2$ | 6.49 | 10.09 | 4.23 |

At $k=1$ one can subtract $1/4$ on the right for $m>2$.
Each entry is checked by squaring in `bounds.py`. The resulting
energy bound before this extra saving is
$$
           -3600+(10-F-G)b+(2s-F)c .
$$
At 1, if $c\ge1$ the last term saves at least $0.07064$.
If $c=0$, some $m_i>2$: otherwise every $m_i=2$ by its average.
This makes every rim degree four, hence every boundary fan
consists of three equilateral triangles, impossible since both
loops would be straight everywhere. So in this case the extra
saving is at least $1/4$. Using $60\le b\le300$ proves lower
bounds $-3084.87796$ at 1 and $-5574$ at $9/2$. Both strictly
exceed the certified catenoid energies. For each fixed competing
mesh with its directors the energy difference is affine in $k$;
the endpoint margins are uniform. This proves item 2 including
the comparison to the restricted infimum.

## 3. An unrestricted face bound

For $3/5\le x\le1$ define
$$
 C(x)=x\sqrt{\tfrac23(1-x)(1+2x)},\qquad
 M(k)=\min_{3/5\le x\le1}\{2-6x^2-4k C(x)\}.
$$
We claim that the mean bond energy over a triangle is at least
$M(k)$, and this is sharp on an equilateral triangle when the
three directors are free. No normal alignment or global planarity
is assumed in this section. The result concerns the bond terms
only; the tilt will be dropped in the unrestricted relaxation.

Use cyclic indices $i,j,l$ on a face; set
$a_i=u_j\cdot u_l$, $z_i=a_i^2$, $t_i=a_i(u_j\times u_l)$,
$q=\sum_i z_i/3=x^2$ for $x\ge0$, and $V=\sum_i(z_i-q)^2$.
Let $\Pi$ be projection onto the plane parallel to this face.
The absolute mean chiral correlation is at most
$$
      \left(\tfrac13\sum_i|\Pi t_i|^2\right)^{1/2}
      \le\sqrt{q(1-q)-V/3}.
$$
The first inequality is Cauchy applied to the three edge directions
and the second drops the lost components. If $x<3/5$, this is
at most $12/25<C(18/25)$ and the quadratic alignment is also
weaker than at $18/25$, proving the bound in this case.

For $x\ge3/5$ we show
$$
                 \sum_i|\Pi t_i|^2\le3C(x)^2 .
$$
The full sum is $T=3q(1-q)-V$ and the required loss is
$b=T-3C(x)^2=x^2(1-x)^2-V$ (here $b$ is local to the face).
There is nothing to prove if $b\le0$. Otherwise it suffices to
show that the least eigenvalue of the Gram matrix of the three
$t_i$ is at least $b$: the omitted component along a unit normal
has squared sum bounded below by that eigenvalue, using that a
square matrix times its transpose has the same eigenvalues in
either order.

Write $p=a_1a_2a_3$ and $\Delta=1-3q+2p$, the determinant
of the director Gram matrix. Since $\Delta\ge0$ and $3q>1$,
$p>0$. The Gram matrix of the $t_i$ has elementary symmetric
functions of its eigenvalues
$$
                  T,\quad S=(3q^2-V/2)\Delta,\quad p^2\Delta^2 .
$$
Indeed the three diagonal terms are $z_i(1-z_i)$ and off-diagonal
terms are $z_i z_j-p$. Equivalently the unscaled crosses are
columns of the cofactor matrix of the director columns. Each
two-column minor sum for a fixed pair is $z_i z_j\Delta$,
by taking the squared norm of their cross product.

For $\delta_i=z_i-q$ we have
$|\delta_1\delta_2\delta_3|\le V^{3/2}/(3\sqrt6)$: at the
extrema on the zero-sum circle two entries coincide (subtract
the multiplier equations). Here $V\le q^2$ since $b>0$
and $x>1/2$. Hence
$$
 p^2=q^3-qV/2+\delta_1\delta_2\delta_3
 \ge x^6-\tfrac{16}{25}x^2 V
 \ge (x^3-\tfrac{2V}{5x})^2 .
$$
Also $p\le x^3$ by AM–GM. Thus write
$V=x^2(1-x)^2 y$ and $p=x^3-u x(1-x)^2 y$,
where $0\le y\le1$ and $0\le u\le2/5$; take $u=0$ when $V=0$.

The three elementary symmetric functions after subtracting $bI$ are
$$
       T-3b,\quad S-2bT+3b^2,\quad
       p^2\Delta^2-bS+b^2(T-b).
$$
All are nonnegative. Here is a finite coefficient check. For
each variable $t=x,y,u$ on its stated interval $[l,h]$, substitute
$t=(l+hZ)/(1+Z)$ with a fresh $Z$ and multiply by $(1+Z)^d$,
where $d$ is its polynomial degree. The nonzero coefficients after
the three substitutions are all positive:

| Function | Input degrees | Output degrees | Count | Smallest nonzero |
|:---|:---|:---|---:|---:|
| First | $(4,1,0)$ | $(3,1,0)$ | 8 | $324/625$ |
| Second | $(8,2,1)$ | $(6,2,1)$ | 42 | $26244/390625$ |
| Third | $(12,4,4)$ | $(8,4,4)$ | 180 | $1714608/1220703125$ |

See `bounds.py`. Upper endpoints follow by continuity.
If a shifted eigenvalue were negative, the monic polynomial
whose roots are the negatives of the shifted eigenvalues would
have a positive root despite its nonnegative coefficients.
This completes the projection estimate.

**Sharpness.** For any $x$ in the minimization take unit planar
vectors $v_i$ from the center to the vertices of an equilateral
triangle and a unit normal $n$. Set
$$
 u_i=\sqrt{(1+2x)/3}\,n+\sqrt{2(1-x)/3}\,(v_i\times n).
$$
The dots are $x$. The planar part of $u_j\times u_l$ is the
product of the two square roots times $v_l-v_j$, with the
required positive sign. Each edge therefore has chiral
correlation $C(x)$. This proves sharpness on one face.
For $3/5\le x<1$, $C(x)<x\sqrt{1-x^2}$, while $x=1$ gives
energy $-4$. Hence for $k>0$, $M(k)>-1-\sqrt{9+4k^2}=:J(k)$,
the independent-bond minimum. Compare the preferred single-pair
twist in [Ding, Pelcovits and Powers (2021), (3)](https://arxiv.org/pdf/2104.14010).

## 4. Consequences for unrestricted sectors

Restore $b$ as the boundary count and denote total perimeter by
$P$. Sum half the face estimates and add half the single-edge
bound on each boundary bond. Every legal state of defined energy
satisfies
$$
 E\ \ge\ 6P+\tfrac32(600-b)M(k)+\tfrac b2 J(k).
$$
This uses positivity of the dual areas, not an assumption about
the interior curvature. One may minimize the right side over
integers $6\le b\le300$ with $P\ge b$. For the catenoid also
$b\le299$. For the disk, the longer perimeter must be at least
seven times the shorter, so $P\ge24$ and $b\ge3+\lceil21/1.73\rceil=16$.
Only a one-variable elementary minimization is required for $M$.
No simultaneous sharpness across adjacent faces is assumed.

The absolute mean chiral correlation on a face is at most
$C_* = C((3+\sqrt{73})/16)$ by maximizing the same estimate.
Thus the absolute slope of **every** energy line is at most
$$
                 6(600-b)C_*+b\le3564 C_*+6<1738 .
$$
Indeed the single-edge slope has absolute value at most two.
The sectors are nonempty: besides the two witnesses, the same
strip triangulation with radius four everywhere and unit height
increments gives a legal intermediate cylinder with $\eta=1$.
Its same-ring bonds have length $8\sin(\pi/20)$ and its oblique
bonds length $\sqrt{1+64\sin^2(\pi/40)}$, both strictly between
1 and 1.73. The normals have positive radial projection by the
strip geometry; constant unit directors suffice.

Each infimum is therefore finite and 1738-Lipschitz, by applying
the common bound in each direction before taking infima. For
either comparison take the catenoid infimum minus its competitor
(the minimum of disk and intermediate infima for the global test).
This difference is continuous. Its nonpositive set is relatively
closed, and at a positive finite infimum of that set the difference
must vanish: a negative value would extend the set to the left.
This says nothing about attainment by a particular mesh or a
crossing at zero. To locate the true threshold one still needs
control of the unrestricted energy differences.
