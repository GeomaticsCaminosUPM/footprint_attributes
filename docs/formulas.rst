Formulas
========

This page gives the exact mathematical formula behind every parameter the
package can produce, together with the source code that implements it and
the reasoning behind each design choice. Formulas are transcribed directly
from the implementation (not textbook restatements). The code blocks below
are pulled live from the source via Sphinx's ``literalinclude``, so they
always match the installed version of the package. Notation follows the
source code: :math:`\varepsilon` denotes a small constant (typically
:math:`10^{-12}`, sometimes :math:`10^{-30}`) added to denominators to avoid
division by zero.

Position / contact-force pipeline (:mod:`footprint_attributes.position`)
--------------------------------------------------------------------------

**Concept.** A building's seismic behaviour depends on how it is attached to
its neighbours: an isolated building can sway freely, one confined on both
sides is restrained but may pound against its neighbours, and one touched
asymmetrically (e.g. only at a corner) can twist. This module models every shared wall as if a
uniform pressure pushed on it from the neighbour's side, then looks at the
resulting force pattern: how strong it is, how much of it is opposed by
walls on the other side (confinement), and how unevenly it is distributed around the building
(spread/torque).


.. figure:: figures/position_scenarios.jpg
   :width: 100%
   :align: center
   :alt: The five classes on hand-built scenarios (``testing_shapes``): the coloured building is the one being classified, thin arrows are the unit pressure on each shared wall, the thick arrow is their resultant (arrows scaled for readability)

   The five classes on hand-built scenarios (``testing_shapes``): the coloured building is the one being classified, thin arrows are the unit pressure on each shared wall, the thick arrow is their resultant (arrows scaled for readability). Each scenario's computed class matches its name.

Every class and contact-force arrow in the pilot regions, live:

.. raw:: html

   <iframe src="_static/maps/index.html?dataset=guatemala&attribute=blockPosition&overlays=position_arrows&zoom=17" width="100%" height="480" style="border:1px solid #cbd5e0;border-radius:6px;" loading="lazy"></iframe>

Pipeline overview
~~~~~~~~~~~~~~~~~~

For every touching pair of footprints, the shared-boundary segments are
extracted as individual 2-point edges. For each edge segment :math:`e`
(belonging to building :math:`i`, touching neighbour :math:`j`), the edge
midpoint and force vector are

.. math::

   \mathbf{f}_e = h_i \, \ell_e \, \hat{\mathbf{n}}_e

where :math:`h_i` is building :math:`i`'s height (1.0 if no height column is
given), :math:`\ell_e` the edge length, and :math:`\hat{\mathbf{n}}_e` the
unit outward normal of the segment (perpendicular to the shared wall). Each
building's raw force vectors are summed to a resultant.

``contactForce``
~~~~~~~~~~~~~~~~~~

.. math::

   \mathbf{F}_i = \sum_{e \in E_i} \mathbf{f}_e
   = \sum_{e \in E_i} h_i \, \ell_e \, \hat{\mathbf{n}}_e

.. math::

   \text{contact\_force}_i = \frac{\lVert \mathbf{F}_i \rVert}{\sqrt{A_i + \varepsilon}}

where :math:`E_i` is the set of touching boundary edge segments of building
:math:`i` and :math:`A_i` its footprint area. The per-edge force magnitude is
proportional to *wall area* (height x length, a "virtual unit pressure"
analogy). The resultant is normalised by :math:`\sqrt{A_i}` (confinement/
pressure per unit boundary, dimensionally like force/length). Buildings with
no touching neighbours get ``contactForce = 0``. Classification divides
``force`` by ``height`` before comparing to thresholds, since raw force
scales linearly with height but thresholds are calibrated for ``height = 1``.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: edge_normal
   :language: python

.. literalinclude:: ../src/footprint_attributes/position.py
   :pyobject: contact_forces_df
   :language: python

The full ``contact_forces_df`` function above computes ``force``,
``confinementRatio``, ``angularAcc`` and ``angle`` together in one pass (they
share the same per-edge force vectors), so it is quoted once here. The sections below explain each of its outputs in turn.


.. figure:: maps/contactForce.jpg
   :width: 100%
   :align: center
   :alt: ``contactForce`` on the three pilot regions (no height column, so every building has height 1)

   ``contactForce`` on the three pilot regions (no height column, so every building has height 1).


.. figure:: maps/detail_contact_forces.jpg
   :width: 100%
   :align: center
   :alt: Close-up: the per-wall force vectors and their resultant, drawn on real buildings. Fill is the resulting ``blockPosition`` class

   Close-up: the per-wall force vectors and their resultant, drawn on real buildings. Fill is the resulting ``blockPosition`` class.

``contactConfinementRatio``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::

   \text{contact\_confinementRatio}_i =
   \frac{\sum_{e \in E_i} \operatorname{clip}\!\left(\lVert \mathbf{f}_e \rVert -
         \mathbf{F}_i \cdot \frac{\mathbf{f}_e}{\lVert \mathbf{f}_e \rVert},\; 0,\;
         \lVert \mathbf{f}_e \rVert\right)}
        {\left(\sum_{e \in E_i} \lVert \mathbf{f}_e \rVert\right) + \varepsilon}

For each wall force :math:`\mathbf{f}_e` the resultant :math:`\mathbf{F}_i` is
projected on the wall's own direction. What is left of
:math:`\lVert \mathbf{f}_e \rVert` after that projection is the part of the
other forces pushing *against* this wall, clipped to
:math:`[0, \lVert \mathbf{f}_e \rVert]`. The ratio is the share of the total
wall force that is opposed by walls on the other side:

- perpendicular walls (a corner) give 0, since each projects fully on itself.
- Several segments on the same side give 0 (their projection exceeds each
  segment's own force and is clipped, it never goes negative).
- Two opposite walls of lengths :math:`a` and :math:`b` give
  :math:`2\min(a, b)/(a + b)`, 1 when they are equal.
- A building touched on three sides (a back wall plus two opposite side
  walls) keeps the opposed share of the side walls, e.g. 0.46 for a 19 m
  back wall and 8.6 m and 7.9 m side walls.

It ranges over :math:`[0, 1]` and is height-invariant (ratio of two force
sums). It is not the plain cancellation ratio
:math:`(\sum \lVert \mathbf{f}_e \rVert - \lVert \mathbf{F}_i \rVert) / \sum
\lVert \mathbf{f}_e \rVert`, which gives 0.29 to two equal perpendicular
walls and lets an unopposed back wall hide a pair of opposite walls.

.. figure:: maps/contact_confinement_ratio.jpg
   :width: 100%
   :align: center
   :alt: ``contactConfinementRatio``: near 0 for buildings pushed from one side, near 1 for buildings whose shared walls face each other and cancel out, the long rows of terraced houses stand out

   ``contactConfinementRatio``: near 0 for buildings pushed from one side, near 1 for buildings whose shared walls face each other and cancel out, the long rows of terraced houses stand out.

``contactAngularAcc``
~~~~~~~~~~~~~~~~~~~~~~~

For each edge, the 2-D torque of that edge's force about the building
centroid :math:`\mathbf{c}_i` is

.. math::

   M_e = r_{e,x} f_{e,y} - r_{e,y} f_{e,x}, \qquad \mathbf{r}_e = \text{midpoint}_e - \mathbf{c}_i

If the edge midpoint lies closer to the centroid than
:math:`\text{min\_dist} = \text{minRadius} \cdot \sqrt{A_i/\pi}` (a fraction
of the equivalent-circle radius), only the sign-consistent ("conservative")
component of that edge's torque is counted, i.e. a close-in edge's moment is
included only if it reduces net torque magnitude instead of amplifying it.
The building-level moment magnitude is the minimum in absolute value across
four such filtered accumulations:

.. math::

   \text{momentum\_mag}_i = \min_k \left| \sum_{e \in E_i} M_e^{(k)} \right|, \quad k \in \{1,2,3,4\}

.. math::

   \text{contact\_angularAcc}_i = \frac{\text{momentum\_mag}_i}{I_{z,i} + \varepsilon} \cdot A_i

where :math:`I_{z,i}` is the polygon's polar second moment of area about its
own centroid. This behaves like a moment/area-normalised angular
acceleration. It scales linearly with height (through the force magnitudes).
Classification divides by ``height`` before comparing to its threshold.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: edge_momentum
   :language: python

``contactAngle``
~~~~~~~~~~~~~~~~~~

``contactAngle`` is the force-weighted mean deviation of each touching
edge's own force from the building's resultant force.

**Step 1, per-edge unfolded angle to the resultant:**

.. math::

   \cos\theta_e = \operatorname{clip}\!\left(
     \frac{\mathbf{f}_e \cdot \mathbf{F}_i}{\lVert \mathbf{f}_e \rVert \, \lVert \mathbf{F}_i \rVert + \varepsilon},
     -1, 1
   \right), \qquad
   \theta_e^{\text{raw}} = \arccos(\cos\theta_e) \in [0, \pi]

**Step 2, fold to** :math:`[0, \pi/2]`:

.. math::

   \theta_e = \min\!\left(\theta_e^{\text{raw}}, \; \pi - \theta_e^{\text{raw}}\right) \in \left[0, \tfrac{\pi}{2}\right]

If either :math:`\mathbf{f}_e` or :math:`\mathbf{F}_i` has near-zero norm
(:math:`< 10^{-12}`), :math:`\theta_e = 0` by convention.

**Step 3, force-weighted aggregation:**

.. math::

   \text{contact\_angle}_i =
   \frac{2\sum_{e \in E_i} \theta_e \, \lVert \mathbf{f}_e \rVert}{\sum_{e \in E_i} \lVert \mathbf{f}_e \rVert + \varepsilon}

i.e. twice the plain force-weighted mean of :math:`\theta_e`. The factor 2
turns each wall's deviation from the resultant into the angle between walls:
two equal walls at an angle :math:`\phi` to each other deviate
:math:`\phi/2` each from their resultant, so a perfect corner reads
:math:`\pi/2` and ``minAngle`` :math:`= \pi/4` means "walls more than 45 deg
apart". With unequal perpendicular walls the resultant leans toward the
longer one: 19 m and 8 m give 1.26, and the shorter wall must be at least
about 20 % of the longer one to pass ``minAngle``. With three or more walls
the value can exceed :math:`\pi/2` and no longer reads as an angle between
walls. The confinement rule decides those cases.

.. note::

   **Why the angle is folded to** :math:`[0, \pi/2]`
   ``contactAngle`` does not use the unfolded :math:`\theta_e^{\text{raw}}
   \in [0, \pi]` directly. That would produce invalid averages whenever a building
   was touched on two *opposite* sides by neighbours of very unequal wall
   length, e.g. a full 10 m wall on the North side and only a 3 m wall on
   the South side. The resultant :math:`\mathbf{F}_i` points mostly toward
   the larger (North) force, so the *minority* South edge's own force vector
   is nearly anti-parallel to :math:`\mathbf{F}_i`
   (:math:`\theta_e^{\text{raw}} \approx \pi`), even though geometrically the
   South neighbour sits directly *opposite* the North one, not
   perpendicular/corner-like at all. Averaging an angle near 0 deg with one
   near 180 deg does not sensibly represent "how spread out are these
   forces", the mean is not meaningful for angles measured in that way.

   Without the fold, that near-:math:`\pi` angle would inflate the force-weighted
   mean by exactly as much as a genuinely perpendicular (corner-like)
   neighbour does, making "opposite, unequal walls" and "true corner"
   indistinguishable via ``contactAngle`` alone, and buildings like this
   would be misclassified as ``"corner"`` instead of ``"lateral"``/``"confined"``.

   Opposition/cancellation between unequal opposing forces is already
   captured by ``contactConfinementRatio`` above. Folding
   :math:`\theta_e^{\text{raw}} \mapsto \min(\theta_e^{\text{raw}}, \pi -
   \theta_e^{\text{raw}})` treats a near-180 deg deviation the same as a
   near-0 deg one, removing the double-counting of the same cancellation
   effect across two different statistics. Only genuinely lateral spread
   (forces pointing in different, non-opposite directions, the true
   "corner" signature) drives ``contactAngle`` up. This is the same
   fold used by ``angle_between_0_90`` in :mod:`footprint_attributes.geometry`
   for undirected-axis comparisons (e.g. ``bearing``, and, applied twice
   to also collapse rectangle symmetry, inside
   ``own_edge_orthogonality_deviation`` for ``ASCE7_parallelityAngle``).

.. literalinclude:: ../src/footprint_attributes/position.py
   :pyobject: resultant_angle
   :language: python


.. figure:: figures/position_metric_space.jpg
   :width: 100%
   :align: center
   :alt: Where each class sits in the space of the four contact metrics, for every building in the three pilot regions

   Where each class sits in the space of the four contact metrics, for every building in the three pilot regions.

``contactHeight``
~~~~~~~~~~~~~~~~~~~~

.. math::

   \text{contact\_height}_i = h_i

The height value used for the computation (1.0 if no height column is
given). Carried through so downstream reuse of the prefixed columns can
undo the height scaling of ``force``/``angularAcc``.

``blockPosition``
~~~~~~~~~~~~~~~~~~~~~~

The four numeric outputs above are combined into a single categorical label
per building. Conceptually: no contact force means ``isolated``. Enough
force on one side means ``lateral``. If that force is also spread across
non-opposite directions (a real corner condition, not just an unequal
opposing pair, see the note above) it becomes ``corner``. Heavy
cancellation of forces means the building is boxed in on multiple sides
(``confined``). And any of the touching cases with a large uneven moment
about the centroid escalates to ``torque``, the case most associated with
torsional damage.

.. image:: figures/block_position_detail.jpg
   :width: 55%
   :align: center
   :alt: Map of a real urban block coloured by blockPosition class

Classification, evaluated on height-normalised force/angularAcc when a
height column is available:

.. math::

   \tilde{F}_i = \frac{\text{force}_i}{h_i}, \qquad
   \tilde{a}_i = \frac{\text{angularAcc}_i}{h_i}

Priority order (later rules override earlier ones):

1. Default: ``"isolated"``.
2. ``"lateral"`` if :math:`\tilde{F}_i > \text{minForce}`.
3. ``"corner"`` if currently ``"lateral"`` **and** ``contactAngle``
   :math:`> \text{minAngle}`.
4. ``"confined"`` if ``confinementRatio`` :math:`> \text{minConfinement}`
   (default 0.2, overrides lateral/corner, so a building touched on two
   opposite sides is confined whatever touches its other sides).
5. ``"torque"`` if currently ``"corner"`` or ``"confined"`` **and**
   :math:`\tilde{a}_i > \text{minAngularAcc}`.

``"isolated"`` buildings (no touching edges) never satisfy rule 2 since
:math:`\tilde F_i = 0`.

.. literalinclude:: ../src/footprint_attributes/position.py
   :pyobject: _Position._classify
   :language: python


.. figure:: maps/block_position.jpg
   :width: 100%
   :align: center
   :alt: ``blockPosition`` for every building in the three pilot regions

   ``blockPosition`` for every building in the three pilot regions.


.. figure:: figures/position_class_shares.jpg
   :width: 90%
   :align: center
   :alt: Share of each class per pilot region

   Share of each class per pilot region.


.. figure:: figures/position_buffer_sensitivity.jpg
   :width: 100%
   :align: center
   :alt: Sensitivity to ``buffer`` (how far apart two footprints may be and still count as touching), all three regions combined

   Sensitivity to ``buffer`` (how far apart two footprints may be and still count as touching), all three regions combined. The default 0.1 m bridges digitisation gaps without merging buildings across narrow alleys.

Shape irregularity indices (:mod:`footprint_attributes.shape`)
------------------------------------------------------------------

**Concept.** Seismic codes penalise plan shapes that depart from a compact,
symmetric rectangle, setbacks, holes, elongated wings, and mass/stiffness
offsets all concentrate stress or induce torsion during an earthquake. Each
code below expresses that departure as one or more dimensionless ratios
computed from the footprint's geometry (its own outline, its convex hull,
its bounding box, and its principal axes of inertia). The three
code-independent indices further down give a code-agnostic summary of
"how irregular is this shape" for comparison across regions/codes.

Every code metric below is live on the pilot regions: switch "Color by" to any of them. The chart on the right shows how many buildings exceed the code limit:

.. raw:: html

   <iframe src="_static/maps/index.html?dataset=san_jose&attribute=EC8_eccentricityRatio&overlays=convex_hull" width="100%" height="480" style="border:1px solid #cbd5e0;border-radius:6px;" loading="lazy"></iframe>

Code-independent indices
~~~~~~~~~~~~~~~~~~~~~~~~~~

**polsbyPopper** (compactness):

.. math::

   \text{polsby\_popper} = \frac{4\pi A}{P^2 + \varepsilon}

:math:`A` is the area and :math:`P` the perimeter of the hole-filled
footprint. Range :math:`(0, 1]`. 1 for a perfect circle.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: polsby_popper
   :language: python


.. figure:: maps/polsbyPopper.jpg
   :width: 100%
   :align: center
   :alt: ``polsbyPopper`` on the pilot regions (green: compact, red: elongated or jagged)

   ``polsbyPopper`` on the pilot regions (green: compact, red: elongated or jagged).

**convexHullIrregularity**:

.. math::

   \text{convex\_hull\_irregularity} = \frac{A_{\text{hull}} - A}{A + \varepsilon}

:math:`A` is the hole-filled footprint's area, :math:`A_{\text{hull}}` its
convex hull's area. 0 for a convex shape. Larger for deeper/larger setbacks
relative to the footprint's own area.

.. image:: figures/compactness_1.jpg
   :width: 35%
   :align: center
   :alt: Footprint outline (black) inside its convex hull (green)

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: convex_hull_irregularity
   :language: python


.. figure:: maps/convexHullIrregularity.jpg
   :width: 100%
   :align: center
   :alt: ``convexHullIrregularity`` on the pilot regions (green: convex)

   ``convexHullIrregularity`` on the pilot regions (green: convex).


.. figure:: maps/detail_convex_hull.jpg
   :width: 100%
   :align: center
   :alt: Close-up: each footprint's convex hull (dashed) and the setback pieces ``hull − footprint`` (hatched) that ``convexHullIrregularity``, ``EC8_compactness`` and the setback ratios are built from

   Close-up: each footprint's convex hull (dashed) and the setback pieces ``hull − footprint`` (hatched) that ``convexHullIrregularity``, ``EC8_compactness`` and the setback ratios are built from.

**inertiaCircleRatio**:

.. math::

   \text{inertia\_circle\_ratio} = \frac{I_{z,\text{circle}}}{|I_z| + \varepsilon}, \qquad
   I_{z,\text{circle}} = \frac{A^2}{2\pi}

:math:`I_z` is the polar second moment of area of the real (not hole-filled)
footprint about its own centroid. :math:`I_{z,\text{circle}}` is the polar
moment of a circle of the same area. Range :math:`(0, 1]`, 1 for a circle
(the circle maximises :math:`I_z` for a given area).

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: inertia_circle_ratio
   :language: python


.. figure:: figures/shape_idealized_shapes.jpg
   :width: 100%
   :align: center
   :alt: The code-independent indices on idealised shapes with a known answer: convex hull (dashed), hull − footprint (hatched), and the largest inscribed circle used by the GNDT construction below

   The code-independent indices on idealised shapes with a known answer: convex hull (dashed), hull − footprint (hatched), and the largest inscribed circle used by the GNDT construction below.


.. figure:: figures/shape_idealized_indices.jpg
   :width: 85%
   :align: center
   :alt: The three code-independent indices side by side on the same shapes

   The three code-independent indices side by side on the same shapes.


.. figure:: figures/shape_buffer_sensitivity.jpg
   :width: 70%
   :align: center
   :alt: Mean index over all pilot-region footprints after a morphological closing ``buffer(+b)

   Mean index over all pilot-region footprints after a morphological closing ``buffer(+b).buffer(−b)``: how much small digitisation noise moves each index.

EC8 (Eurocode 8)
~~~~~~~~~~~~~~~~~~

All EC8 quantities use the centre-of-mass/centre-of-stiffness model and
principal-inertia computation below, plus the Mohr's-circle worst-case
optimisation described in *Eccentricity optimisation*. The building is
idealised as a hollow box (uniform perimeter walls + one slab). The
eccentricity :math:`e` between its centre of mass and centre of stiffness is
what drives torsional response under lateral (seismic) loading: the
farther apart they are relative to the building's torsional radius, the more
the building twists instead of translating.

.. image:: figures/box_idealization_and_eccentricity.jpg
   :width: 60%
   :align: center
   :alt: Hollow-box idealisation showing centre of mass, centre of stiffness, and eccentricity vector


.. figure:: figures/shape_centre_of_mass_stiffness.jpg
   :width: 100%
   :align: center
   :alt: Centre of mass (slab + walls) and centre of stiffness (walls only) under the hollow-box model, on four test shapes

   Centre of mass (slab + walls) and centre of stiffness (walls only) under the hollow-box model, on four test shapes. A symmetric shape has zero eccentricity. The asymmetric L has the largest offset.

Torsional radius of the hollow box
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

EN 1998-1 §4.2.3.2 asks, for each horizontal direction of the seismic action, that

.. math::

   e_o \le 0.30\, r, \qquad r \ge l_s, \qquad
   r = \sqrt{\frac{K_\theta}{K}}

where :math:`K` is the lateral stiffness in the direction of the action, :math:`K_\theta` the
torsional stiffness about the centre of stiffness, :math:`e_o` the eccentricity perpendicular to
the action and :math:`l_s` the radius of gyration of the floor mass. A footprint does not say where
the walls and columns are, so the hollow-box model supplies both stiffness and mass: a slab plus
perimeter walls (exterior ring and courtyards) of height :math:`H = 3\ \text{m}`, all of the
**same thickness and density**.

*Stiffness* (walls only, so the centre of stiffness is the boundary centroid). A wall has the same
thickness everywhere, so its in-plane stiffness is proportional to its length (:math:`k = 1` per
metre) and it only resists forces along itself. For a segment of length :math:`\ell`, direction
:math:`\mathbf{t}` and perpendicular distance :math:`d` from the centre of stiffness:

.. math::

   \mathbf{K} = \sum \ell\, \mathbf{t}\mathbf{t}^{\mathsf T}, \qquad
   K(\mathbf{u}) = \mathbf{u}^{\mathsf T}\mathbf{K}\,\mathbf{u}, \qquad
   K_\theta = \sum \ell\, d^2

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: wall_stiffness
   :language: python

*Mass* (slab and walls, so the centre of mass is pulled towards the walls). With equal thickness
and density the thickness cancels: the slab weighs :math:`A` and the walls :math:`H P`
(:math:`P` = perimeter). About the centre of mass :math:`\mathbf{c}_m`:

.. math::

   M = A + H P, \qquad
   I = (I_1 + I_2) + A\,\lVert \mathbf{c}_{\text{slab}} - \mathbf{c}_m \rVert^2
       + H\Bigl(I_{\text{line}} + P\,\lVert \mathbf{c}_{\text{wall}} - \mathbf{c}_m \rVert^2\Bigr),
   \qquad l_s = \sqrt{I / M}

where :math:`I_1 + I_2` is the polar moment of the slab about its centroid and
:math:`I_{\text{line}} = \sum \ell\,(\lVert \mathbf{m} - \mathbf{c}_{\text{wall}} \rVert^2 + \ell^2/12)`
that of the boundary line about its own centroid (:math:`\mathbf{m}` = segment midpoint).

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: floor_radius_of_gyration
   :language: python

:math:`K` scales with length and :math:`K_\theta` with length cubed, so :math:`r` is a **length**
and the ratios are dimensionless. For a rectangle :math:`L_x \times L_y` the code reproduces the
closed forms (checked in the tests):

.. math::

   r_t^2 = \frac{\min(L_x, L_y)\,(L_x+L_y)}{4}, \qquad
   l_s^2 = \frac{A\,\dfrac{L_x^2+L_y^2}{12} + H\Bigl(\dfrac{L_xL_y(L_x+L_y)}{2}
           + \dfrac{L_x^3+L_y^3}{6}\Bigr)}{A + 2H(L_x+L_y)}

With ``wall_height=0`` the floor mass is the slab alone and :math:`l_s^2 = (L_x^2+L_y^2)/12`, the
textbook value, and then the ratio is scale invariant. With the walls it depends slightly on plan
size, because the walls have a fixed height while the slab grows with area.

**EC8_eccentricityRatio** (:math:`e/r`), limit :math:`\le 0.30`: the worst direction
:math:`\mathbf{u}` of the seismic action,

.. math::

   \text{EC8\_eccentricityRatio} = \max_{\mathbf{u}}
   \frac{|\mathbf{e}\times\mathbf{u}|}{r(\mathbf{u})}, \qquad
   r(\mathbf{u}) = \sqrt{\frac{K_\theta}{K(\mathbf{u})}}

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: EC8EccentricityRatio
   :language: python

.. note::

   :math:`e/r` also changes slightly with plan size: the centre of mass mixes slab mass (area) and
   wall mass (perimeter times the fixed wall height). This comes from the mass model, not a unit
   mistake.

.. figure:: maps/EC8_eccentricityRatio.jpg
   :width: 100%
   :align: center
   :alt: ``EC8_eccentricityRatio``

   ``EC8_eccentricityRatio``. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**EC8_radiusRatio** (:math:`r_t/l_s`), limit :math:`\ge 1.0` (regular when the torsional radius is
at least the radius of gyration, as in EN 1998-1): the worst direction is the stiffest one,

.. math::

   \text{EC8\_radiusRatio} = \min_{\mathbf{u}} \frac{r(\mathbf{u})}{l_s}
   = \frac{1}{l_s}\sqrt{\frac{K_\theta}{K_{\max}}}, \qquad
   K_{\max} = \text{largest eigenvalue of } \mathbf{K}

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: EC8RadiusRatio
   :language: python

.. warning::

   The ``"legacy"`` model computes :math:`r_t=\sqrt{I_t/I_j}` from area moments of inertia
   (:math:`I_t = I_1 + I_2 + A e^2`, :math:`I_j` the moment about the analysis axis). Both are in
   :math:`\text{m}^4`, so :math:`r_t` has no length units while :math:`r_g` is in metres: the radius
   ratio falls like 1 / plan size (a square gives 0.69, 0.35, 0.17 and 0.09 at 5, 10, 20 and 40 m) and
   is compared with a limit of :math:`\le 1`. It is selected with
   ``ec8_model="legacy"`` (``shape.EC8(gdf, ec8_model="legacy")``).

.. figure:: maps/EC8_radiusRatio.jpg
   :width: 100%
   :align: center
   :alt: ``EC8_radiusRatio``

   ``EC8_radiusRatio`` from a ``legacy`` model run.

**EC8_compactness**, limit :math:`\ge 0.95`. Source: EN 1998-1 4.2.3.2(3), a setback is acceptable if the area between the floor outline and its convex envelope is at most 5% of the floor area:

.. math::

   \text{EC8\_compactness} =
   \begin{cases}
     1 - \dfrac{A_{\text{gap}}}{A_{\text{filled}} + \varepsilon} & A_{\text{filled}} > \varepsilon \\
     1 & \text{otherwise}
   \end{cases}

:math:`A_{\text{gap}}` is the area of the single largest connected component
of ``hull(filled).difference(filled)``: not the sum of all setback pieces.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: EC8Compactness
   :language: python


.. figure:: maps/EC8_compactness.jpg
   :width: 100%
   :align: center
   :alt: ``EC8_compactness``

   ``EC8_compactness``. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

ASCE 7
~~~~~~~~

**ASCE7_setbackRatio**: how deep is the largest re-entrant corner (a
protruding "wing" or notch) relative to the building's own footprint
dimensions, limit :math:`\le 0.20` (ASCE 7 limit as in Ureña-Pliego et al. 2026, Table 4):

.. math::

   \text{ASCE7\_setbackRatio} = \min\!\left(\frac{b_1}{L_1 + \varepsilon}, \frac{b_2}{L_2 + \varepsilon}\right)

using the dominant setback piece and bounding-box directions (see
*GNDT setback construction* below).

.. image:: figures/setback_step_1.jpg
   :width: 40%
   :align: center
   :alt: Convex-hull-minus-footprint setback pieces (green) on a T-shaped building

.. image:: figures/setback_step_2.jpg
   :width: 40%
   :align: center
   :alt: b1, b2 measured on the circumscribed rectangle of each setback piece

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: ASCE7SetbackRatio
   :language: python


.. figure:: maps/ASCE7_setbackRatio.jpg
   :width: 100%
   :align: center
   :alt: ``ASCE7_setbackRatio``

   ``ASCE7_setbackRatio``. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**ASCE7_holeRatio**: how large is the biggest interior courtyard/hole
relative to the filled footprint, limit :math:`\le 0.25` (ASCE 7 limit as in Ureña-Pliego et al. 2026, Table 4):

.. math::

   \text{ASCE7\_holeRatio} = \max_{\text{holes}} \frac{A_{\text{filled}} - A_{\text{poly}}}{A_{\text{filled}} + \varepsilon}

The largest single hole's area fraction (holes below 0.1% of the filled
area are ignored).

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: ASCE7HoleRatio
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: max_hole_area_ratio
   :language: python


.. figure:: maps/ASCE7_holeRatio.jpg
   :width: 100%
   :align: center
   :alt: ``ASCE7_holeRatio``: courtyards are rare in these regions, so nearly every building complies

   ``ASCE7_holeRatio``: courtyards are rare in these regions, so nearly every building complies. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**ASCE7_parallelityAngle**, limit :math:`\le 5°`:

A purely per-building measure of how far a polygon's own edges are from
forming a rectilinear frame (two directions 90° apart), computed by
:func:`~footprint_attributes.geometry.own_edge_orthogonality_deviation`.
Every edge of every ring (exterior plus holes), weighted by length, votes on
the polygon's own dominant edge direction :math:`\hat{d}` via an
angle-doubling circular mean (:math:`4\theta`: once for the 180°
undirected-edge fold, once for the 90° rectangle-symmetry fold, undone by
dividing the resulting angle by 4):

.. math::

   \hat{d} = \tfrac{1}{4}\,\operatorname{atan2}\!\left(
     \sum_e w_e \sin(4\theta_e),\;
     \sum_e w_e \cos(4\theta_e)
   \right), \qquad w_e = \frac{\ell_e}{\sum_e \ell_e}

Each edge's deviation from :math:`\hat{d}` is then folded to
:math:`[0°, 45°]` (the same undirected-axis fold as ``angle_between_0_90``,
applied a second time to collapse the 90° rectangle symmetry) and averaged,
length-weighted:

.. math::

   \text{ASCE7\_parallelityAngle} = \sum_e w_e \,
     \min\!\bigl(\angle(\hat{d}, \hat{e}),\; 90° - \angle(\hat{d}, \hat{e})\bigr)

0° means the building's edges genuinely reduce to two perpendicular
directions (a rectangle, or any orthogonal L/T/U-shape). Higher means the
edges are mutually skewed (e.g. a trapezoidal or rhomboid footprint). This
needs no bounding box, neighbour, block, or dataset-wide reference
direction. It is not measured against the raw +X (map-projection) axis or
the dataset's own dominant orientation, which break down at city scale (see
the class docstring below for the full rationale).

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: polygon_edge_orientations
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: own_edge_orthogonality_deviation
   :language: python

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: ASCE7ParalelityAngle
   :language: python


.. figure:: maps/ASCE7_parallelityAngle.jpg
   :width: 100%
   :align: center
   :alt: ``ASCE7_parallelityAngle``

   ``ASCE7_parallelityAngle``. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

GNDTII (Italian GNDT Level II)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The GNDT parameters need a definition of the building's "main
rectangular element" that works even for very irregular plans, the
inscribed-circle construction below finds it by inscribing the largest
circle that fits in the footprint, then using where that circle touches the
boundary to infer the width of the solid mass around it.

.. image:: figures/circle_step_1.jpg
   :width: 23%
.. image:: figures/circle_step_2.jpg
   :width: 23%
.. image:: figures/circle_step_3.jpg
   :width: 23%
.. image:: figures/circle_step_4.jpg
   :width: 23%

*Left to right: inscribe the largest circle. Find its tangent points on the
boundary. Project them onto the principal axes. Circumscribe the
main-element rectangle* :math:`a_1 \times a_2`.


The same construction on four prototype plans, L, T, cross-like (Q) and
L-with-a-diagonal-wing (LT), showing the resulting :math:`L_1, L_2`,
:math:`a_1, a_2` and setback :math:`b` dimensions:

.. image:: figures/L_3.jpg
   :width: 24%
.. image:: figures/T_3.jpg
   :width: 24%
.. image:: figures/Q_3.jpg
   :width: 24%
.. image:: figures/LT_3.jpg
   :width: 24%


.. figure:: figures/basic_lengths_test_shapes_bbox.jpg
   :width: 100%
   :align: center
   :alt: The package's own computation of every basic length on the hand-built test shapes (bounding-box axes)

   The package's own computation of every basic length on the hand-built test shapes (bounding-box axes). The asymmetric L's setback ratio comes out at exactly 0.40, the value built into the shape.


.. figure:: figures/basic_lengths_test_shapes_inertia.jpg
   :width: 100%
   :align: center
   :alt: The same dimensions measured along the principal axes of inertia instead

   The same dimensions measured along the principal axes of inertia instead.


.. figure:: maps/detail_basic_lengths.jpg
   :width: 100%
   :align: center
   :alt: Close-up: the basic lengths drawn on real irregular buildings in each pilot region

   Close-up: the basic lengths drawn on real irregular buildings in each pilot region.

All GNDTII beta parameters use the dominant :math:`(a, L)` configuration from
this construction, picked per building as whichever of :math:`(L_1, a_1)` /
:math:`(L_2, a_2)` maximises :math:`L \cdot a`:

.. math::

   (a_{\text{dom}}, L_{\text{dom}}) =
   \begin{cases}
     (a_1, L_1) & L_1 a_1 \ge L_2 a_2 \\
     (a_2, L_2) & \text{otherwise}
   \end{cases}

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: _gndt_dominant_a
   :language: python

**GNDTII_beta1_mainShapeSlenderness**:

.. math::

   \beta_1 = \frac{a_{\text{dom}}}{L_{\text{dom}} + \varepsilon}

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: GNDTIIBeta1MainShapeSlenderness
   :language: python


.. figure:: maps/GNDTII_beta1_mainShapeSlenderness.jpg
   :width: 100%
   :align: center
   :alt: ``GNDTII_beta1_mainShapeSlenderness`` (grade A: β1 ≥ 0

   ``GNDTII_beta1_mainShapeSlenderness`` (grade A: β1 ≥ 0.8). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**GNDTII_beta2_setbackRatio**: same formula as ``ASCE7_setbackRatio`` above,
under a different compliance table.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: GNDTIIBeta2SetbackRatio
   :language: python


.. figure:: maps/GNDTII_beta2_setbackRatio.jpg
   :width: 100%
   :align: center
   :alt: ``GNDTII_beta2_setbackRatio`` (grade A: β2 ≤ 0

   ``GNDTII_beta2_setbackRatio`` (grade A: β2 ≤ 0.1). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**GNDTII_beta4_eccentricityRatio**:

.. math::

   \beta_4 = \frac{\lVert \mathbf{cm} - \mathbf{cs} \rVert}{a_{\text{dom}} + \varepsilon}

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: GNDTIIBeta4EccentricityRatio
   :language: python


.. figure:: maps/GNDTII_beta4_eccentricityRatio.jpg
   :width: 100%
   :align: center
   :alt: ``GNDTII_beta4_eccentricityRatio`` (grade A: β4 ≤ 0

   ``GNDTII_beta4_eccentricityRatio`` (grade A: β4 ≤ 0.2). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**GNDTII_beta6_setbackSlenderness**:

.. math::

   \beta_6 = \frac{c}{b + \varepsilon}

where :math:`b` is the winning setback configuration's own width and
:math:`c` the protrusion width of the solid footprint measured perpendicular
to :math:`b`, through the setback piece's centroid.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: GNDTIIBeta6SetbackSlenderness
   :language: python


.. figure:: maps/GNDTII_beta6_setbackSlenderness.jpg
   :width: 100%
   :align: center
   :alt: ``GNDTII_beta6_setbackSlenderness`` (grade A: β6 ≥ 0

   ``GNDTII_beta6_setbackSlenderness`` (grade A: β6 ≥ 0.5). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.


.. figure:: figures/basic_lengths_gndt_ratios.jpg
   :width: 100%
   :align: center
   :alt: Distribution of the three GNDT ratios built on the basic lengths, per pilot region. Dashed line = grade-A boundary

   Distribution of the three GNDT ratios built on the basic lengths, per pilot region. Dashed line = grade-A boundary.

CSCR 2010 (Costa Rica)
~~~~~~~~~~~~~~~~~~~~~~~~

**CSCR2010_eccentricityRatio** (:math:`e/l`):

.. math::

   \text{CSCR2010\_eccentricityRatio} =
   \frac{|e \cos(x_{\text{opt}} - b)|}{l(x_{\text{opt}}) + \varepsilon}

Full derivation of :math:`e`, :math:`b`, :math:`x_{\text{opt}}`, :math:`l`
in *Eccentricity optimisation* below.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: CSCR2010EccentricityRatio
   :language: python


.. figure:: maps/CSCR2010_eccentricityRatio.jpg
   :width: 100%
   :align: center
   :alt: ``CSCR2010_eccentricityRatio`` (regular: e/l ≤ 0

   ``CSCR2010_eccentricityRatio`` (regular: e/l ≤ 0.05). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

NTC-23 (Mexico)
~~~~~~~~~~~~~~~~~

**NTC23_setbackRatio**: identical formula to ``ASCE7_setbackRatio`` /
``GNDTII_beta2_setbackRatio`` above, against a more lenient limit
(:math:`\le 0.40`).

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: NTC23SetbackRatio
   :language: python


.. figure:: maps/NTC23_setbackRatio.jpg
   :width: 100%
   :align: center
   :alt: ``NTC23_setbackRatio``: same ratio as ASCE 7 against the more lenient 0

   ``NTC23_setbackRatio``: same ratio as ASCE 7 against the more lenient 0.40 limit. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**NTC23_holeRatio**: how large the hole is relative to the building's own
cross-section through it (not relative to the whole footprint area,
as ``ASCE7_holeRatio`` does), limit :math:`\le 0.40`. This matches NTC-23 5.2.5.1, which uses a reduction of the diaphragm width above 40%, so the ratio is width based, not area based:

.. math::

   \text{NTC23\_holeRatio} = \max_{\text{holes}} \frac{h}{L + \varepsilon}

:math:`h` is the shorter side of the hole's own minimum rotated bounding box
(independent of the building's own axes). :math:`L` is the length of the
intersection segment of the building's filled footprint with a line through
the hole's centroid, drawn along the hole's own longer axis direction.

.. image:: figures/hole_ratio.jpg
   :width: 45%
   :align: center
   :alt: Hole's own bounding box (b1, b2, green) versus the building's bounding box (L1, L2, red)

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: NTC23HoleRatio
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: hole_h_over_l
   :language: python


.. figure:: maps/NTC23_holeRatio.jpg
   :width: 100%
   :align: center
   :alt: ``NTC23_holeRatio``

   ``NTC23_holeRatio``. Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.

**NTC23_heightSlenderness**: aspect ratio of the building, total height over its
main-shape width, limit :math:`\le 2.5`:

.. math::

   \text{NTC23\_heightSlenderness} = \frac{H}{B}, \qquad B = \max(a_1, a_2)

:math:`H` is the building height (your ``height_column``, default ``"height"``) and
:math:`a_1`, :math:`a_2` the two main-shape widths of the inscribed-circle construction (GNDT-II,
paper fig. 7) along the minimum-bounding-box axes, the same ``a1`` / ``a2`` as ``sizeA1`` / ``sizeA2`` in
``exposure_database``. For a plain rectangle :math:`a_1 = a_2` is the short side. Without a height column the
parameter is skipped. **Fallback:** where ``a1`` / ``a2`` are not finite or not positive (degenerate
footprints) :math:`B` is the short side :math:`L_2` of the minimum bounding rectangle.

**Which B.** NTC 2023 §9.3.6 takes :math:`B` as the smallest plan dimension of the structural system.
That is the main-shape width :math:`a`, so :math:`B = \max(a_1, a_2)`. A wing or a setback does not
count as the building width. For an L-shape of 30 m sides with 8 m wings :math:`B` is about 8 m.

**Source.** NTC 2023 §9.3.6 (PDF p. 115 of ``10.-ntc-sismo-2023.pdf``): "relación de aspecto
H/B igual o menor que 2.5 ... la altura total del edificio sobre el nivel de desplante, H, y la
menor dimensión en planta del sistema estructural, B". The 2.5 limit belongs to the simplified
soil-structure interaction method (structures below 30 m), so it is a slenderness reference the
code gives, not a seismic regularity requirement.

**Where the other norms stand** (checked against the texts in ``norms/``):

- *EC8 (UNE-EN 1998-1:2018)*: §4.2.3.2(5) (PDF p. 65) limits only the **plan** slenderness,
  "λ = Lmáx./Lmín. del edificio en planta no debe ser mayor de 4". That is ``slendernessBbox`` /
  ``slendernessInertia`` here. EC8 has no building height-over-plan-dimension limit. Its other
  height ratios belong to single walls (``hef/tef`` and ``l/h`` of Table 9.2, and the plan aspect
  ratio of simple masonry buildings in §9.7.2), which cannot be computed from a footprint and a height.
- *CSCR 2010/2014*: the only slenderness limits are wall-level (§9.7.10 wall height / thickness,
  shear-wall segment aspect ratio 3.5 in chapter 11). §4.3.1 height regularity is about vertical
  continuity and storey shear capacity.
- *ASCE 7* and the *GNDT-II* manual are not in ``norms/`` as text (``Lopez_et_al_AnOverallEvaluation_1999.pdf``
  is a scan), so no limit is implemented for them.
- The textbook of Bazán and Meli (``Diseno_Sismico_de_Edificios``, fig. 5.13, PDF p. 173) says the
  former Mexico City norm treats a structure as regular only if H/A does not exceed 2.5 and
  recommends not exceeding 4: the same 2.5 as above, as a recommendation, not a code clause.

The generic ``vertical=True`` slenderness (:math:`h / L_2`) stays available without a limit.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: NTC23HeightSlenderness
   :language: python

Slenderness
~~~~~~~~~~~~~

Plan slenderness (``bbox`` or ``inertia`` method):

.. math::

   \text{slenderness\_bbox} = \frac{L_1^{\text{bbox}}}{L_2^{\text{bbox}} + \varepsilon}, \qquad
   \text{slenderness\_inertia} = \frac{L_1^{\text{inertia}}}{L_2^{\text{inertia}} + \varepsilon}

where :math:`L_1, L_2` come from the bounding-box / inertia direction
methods below. Checked against the EC8 slenderness limit table for both
variants.

Vertical slenderness (``vertical=True``, either method):

.. math::

   \text{slenderness}_{\text{vertical}} = \frac{h}{L_2 + \varepsilon}

:math:`h` is from the given height column, :math:`L_2` the shorter plan
dimension for the selected method.

.. literalinclude:: ../src/footprint_attributes/shape.py
   :pyobject: _SlendernessMethod.compute
   :language: python


.. figure:: maps/slendernessInertia.jpg
   :width: 100%
   :align: center
   :alt: ``slendernessInertia`` (EC8 limit: 4

   ``slendernessInertia`` (EC8 limit: 4.0). Green complies with the code limit, red exceeds it. The share of buildings exceeding the limit is given above each region.


.. figure:: maps/slendernessBbox.jpg
   :width: 100%
   :align: center
   :alt: ``slendernessBbox``: same limit, bounding-box dimensions

   ``slendernessBbox``: same limit, bounding-box dimensions.


.. figure:: figures/shape_metric_distributions.jpg
   :width: 100%
   :align: center
   :alt: Distribution of every code shape metric in the three pilot regions, with each code's limit

   Distribution of every code shape metric in the three pilot regions, with each code's limit.


.. figure:: figures/shape_code_exceedance.jpg
   :width: 85%
   :align: center
   :alt: Share of buildings exceeding each code limit, per pilot region

   Share of buildings exceeding each code limit, per pilot region.

Direction / orientation (:mod:`footprint_attributes.direction`)
---------------------------------------------------------------------

Two methods, both returning :math:`(L_1, \text{dir}_1, L_2, \text{dir}_2, \text{bearing})`.
Both are drawn live below (bounding box and inertia axis overlays):

.. raw:: html

   <iframe src="_static/maps/index.html?dataset=santo_domingo&attribute=slendernessBbox&overlays=bounding_box,inertia_axis&zoom=17.5&view=2d" width="100%" height="480" style="border:1px solid #cbd5e0;border-radius:6px;" loading="lazy"></iframe>

**direction.inertia** (used for the ``bearing`` column and EC8-style
eccentricity): the inertia tensor's larger eigenvalue corresponds to the
axis of greater bending stiffness, which is physically the *shorter* plan
dimension (a moment-of-inertia tensor is like a covariance matrix with x/y
roles swapped), so the eigenvector roles are swapped:

.. math::

   \text{dir}_1 = \text{eig\_dir}_2 \quad (\text{physically the longer side}), \qquad
   \text{dir}_2 = \text{eig\_dir}_1 \quad (\text{the weak/shorter axis})

Side lengths via a closed-form approximation:

.. math::

   s = \sqrt{\frac{I_1}{I_2 + \varepsilon}} \quad (\text{slenderness}), \qquad
   L_1 = \sqrt{A \cdot s}, \qquad L_2 = \frac{A}{L_1 + \varepsilon}

exact for a true rectangle (reduces to the real side lengths), an average
side length otherwise.

.. literalinclude:: ../src/footprint_attributes/direction.py
   :pyobject: inertia
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: inertia_side_lengths
   :language: python

**direction.bbox**: :math:`(L_1, \text{dir}_1, L_2, \text{dir}_2)` directly
from the exact minimum rotated bounding rectangle (rotating calipers), with
:math:`L_1 \ge L_2` enforced by swapping if needed.

.. literalinclude:: ../src/footprint_attributes/direction.py
   :pyobject: bbox
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: min_bounding_box
   :language: python


.. figure:: figures/direction_methods_test_shapes.jpg
   :width: 100%
   :align: center
   :alt: Both axis methods on the hand-built test shapes: minimum bounding box (orange) vs

   Both axis methods on the hand-built test shapes: minimum bounding box (orange) vs. principal axes of inertia (dashed). They agree on simple shapes and can differ on irregular ones such as the X-shape, whose minimum-area box is tilted.


.. figure:: figures/direction_rectangle_bearing.jpg
   :width: 100%
   :align: center
   :alt: Validation: a 20 × 10 m rectangle rotated by a known angle, both methods return ``bearing = −angle``

   Validation: a 20 × 10 m rectangle rotated by a known angle, both methods return ``bearing = −angle``.

**bearing** column:

.. math::

   \phi = \arctan_2(\text{dir}_{2,x}, \, \text{dir}_{2,y}), \qquad
   \phi' = ((\phi + \pi) \bmod 2\pi) - \pi

.. math::

   \text{bearing} =
   \frac{180}{\pi}
   \begin{cases}
     \phi' - \pi & \phi' > \pi/2 \\
     \phi' + \pi & \phi' < -\pi/2 \\
     \phi' & \text{otherwise}
   \end{cases}
   \; \in [-90°, 90°]

Applied to :math:`\text{dir}_2`: the weak (shorter-dimension) axis.
Clockwise from geographic North (+y in UTM). Folded to :math:`\pm 90°` since
an axis is undirected (same fold family as ``contactAngle`` and
``ASCE7_parallelityAngle`` above).

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: bearing_from_dir
   :language: python


.. figure:: maps/bearing.jpg
   :width: 100%
   :align: center
   :alt: ``bearing`` (inertia method) on the pilot regions. The colour ramp is cyclic because −90° and +90° are the same axis

   ``bearing`` (inertia method) on the pilot regions. The colour ramp is cyclic because −90° and +90° are the same axis.


.. figure:: maps/detail_direction.jpg
   :width: 100%
   :align: center
   :alt: Close-up: minimum bounding boxes (orange) and inertia axes (solid: L1, dashed: L2) on real buildings

   Close-up: minimum bounding boxes (orange) and inertia axes (solid: L1, dashed: L2) on real buildings.


.. figure:: figures/direction_bbox_vs_inertia.jpg
   :width: 100%
   :align: center
   :alt: ``bearing`` from the two methods, per building: most points lie on the diagonal. The off-diagonal points are irregular or near-square footprints

   ``bearing`` from the two methods, per building: most points lie on the diagonal. The off-diagonal points are irregular or near-square footprints.


.. figure:: figures/direction_bearing_rose.jpg
   :width: 100%
   :align: center
   :alt: Orientation roses of the short axis: each region's street grid shows up as two peaks 90° apart

   Orientation roses of the short axis: each region's street grid shows up as two peaks 90° apart.


.. figure:: maps/L1.jpg
   :width: 100%
   :align: center
   :alt: ``L1`` (longer plan dimension, bounding-box method)

   ``L1`` (longer plan dimension, bounding-box method).

Eccentricity optimisation (:mod:`footprint_attributes.eccentricity`)
--------------------------------------------------------------------------

Shared setup for both EC8 and CSCR2010, based on a Mohr's-circle
parameterisation of the principal moments of inertia :math:`I_1 \ge I_2`:

.. math::

   c = \frac{I_1 + I_2}{2} \quad (\text{Mohr's-circle centre}), \qquad
   r = \frac{I_1 - I_2}{2} \quad (\text{Mohr's-circle radius})

.. math::

   I(x) = c - r\cos(2x) \quad (\text{moment of inertia at analysis angle } x)

.. math::

   b = \operatorname{atan2}\bigl(\text{dir}_1 \times \mathbf{e}, \; \text{dir}_1 \cdot \mathbf{e}\bigr)
   \quad (\text{signed angle from dir}_1 \text{ to eccentricity vector } \mathbf{e} = \mathbf{cm}-\mathbf{cs})

:math:`b = 0` if :math:`\lVert \mathbf{e} \rVert < 10^{-10}` (negligible
eccentricity). :math:`x_{\text{opt}}` is found by a coarse grid search over
:math:`x \in [0, \pi)` followed by golden-section refinement, maximising the
relevant objective below.

.. literalinclude:: ../src/footprint_attributes/eccentricity.py
   :pyobject: mohr_params
   :language: python

.. literalinclude:: ../src/footprint_attributes/eccentricity.py
   :pyobject: _signed_angle
   :language: python

**EC8 objective and outputs**:

.. math::

   \text{objective}_{\text{EC8}}(x) = \cos^2(x-b)\,\bigl(c - r\cos(2x)\bigr), \qquad
   x_{\text{opt}} = \arg\max_x \; \text{objective}_{\text{EC8}}(x)

.. math::

   I_t = I_1 + I_2 + A\,e^2, \qquad e = \lVert \mathbf{e} \rVert, \qquad
   I_j(x_{\text{opt}}) = c - r\cos(2 x_{\text{opt}})

.. math::

   r_t = \sqrt{\frac{I_t}{I_j(x_{\text{opt}}) + \varepsilon}}, \qquad
   r_g = \sqrt{\frac{I_1+I_2}{A + \varepsilon}}

:math:`x_{\text{opt}} = 0` trivially when :math:`e < 10^{-10}`.

.. literalinclude:: ../src/footprint_attributes/eccentricity.py
   :pyobject: optimise_ec8
   :language: python

**EC8 with perimeter-wall stiffness (default)**: :func:`footprint_attributes.eccentricity.optimise_ec8_walls`
maximises :math:`|\mathbf{e}\times\mathbf{u}(p)|^2\,K(p)` over the direction :math:`p` of the action with the
same grid search plus golden-section refinement, and obtains the radius ratio in closed form from the largest
eigenvalue of :math:`\mathbf{K}`. The area-moment objective below is used with ``ec8_model="legacy"``.

.. literalinclude:: ../src/footprint_attributes/eccentricity.py
   :pyobject: optimise_ec8_walls
   :language: python

**CSCR 2010 objective and outputs**:

.. math::

   I_{\text{max}}(x) = c + r\cos(2x), \qquad I_{\text{min}}(x) = c - r\cos(2x)

.. math::

   \text{objective}_{\text{CSCR}}(x) =
   \begin{cases}
     0 & |I_{\text{min}}(x)| < 10^{-30} \\
     \cos^4(x-b) \cdot \dfrac{I_{\text{max}}(x)}{I_{\text{min}}(x)} & \text{otherwise}
   \end{cases}

.. math::

   x_{\text{opt}} = \arg\max_x \; \text{objective}_{\text{CSCR}}(x), \qquad
   e_{\text{proj}} = |e \cos(x_{\text{opt}} - b)|

.. math::

   l = \sqrt{A + \varepsilon} \left( \frac{I_{\text{max}}(x_{\text{opt}})}{I_{\text{min}}(x_{\text{opt}}) + \varepsilon} \right)^{0.25}

.. literalinclude:: ../src/footprint_attributes/eccentricity.py
   :pyobject: optimise_cscr
   :language: python

Feeder geometry (:mod:`footprint_attributes.geometry`)
------------------------------------------------------------

These quantities are not reported directly but feed into the parameters
above.

**Centre of mass / centre of stiffness** (hollow-box assumption):

.. math::

   \mathbf{cm}_i = \frac{A_i\,\mathbf{c}_{\text{slab},i} + w_i\,\mathbf{c}_{\text{wall},i}}{A_i + w_i + \varepsilon},
   \qquad w_i = P_i \cdot h_{\text{wall}}, \qquad \mathbf{cs}_i = \mathbf{c}_{\text{wall},i}

:math:`\mathbf{c}_{\text{slab},i}` is the polygon (area) centroid,
:math:`\mathbf{c}_{\text{wall},i}` the boundary (perimeter) centroid,
:math:`P_i` the perimeter, and :math:`h_{\text{wall}} = 3.0` m the default
wall height (cancels out of CM for identical additional storeys, sets the
relative weight of wall vs. slab mass for one storey). Degenerate (zero
area & perimeter) geometries fall back to the slab centroid.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: centre_of_mass_and_stiffness
   :language: python

**Principal second moment of area**: exact closed form per polygon about
its own centroid, via the shoelace/Green's-theorem identity over polygon
edges:

.. math::

   I_{xx} = \frac{1}{12}\sum_k \text{cross}_k\,(y_k^2 + y_k y_{k+1} + y_{k+1}^2), \qquad
   I_{yy} = \frac{1}{12}\sum_k \text{cross}_k\,(x_k^2 + x_k x_{k+1} + x_{k+1}^2)

.. math::

   I_{xy} = -\frac{1}{24}\sum_k \text{cross}_k\,(x_k y_{k+1} + 2x_k y_k + 2x_{k+1}y_{k+1} + x_{k+1}y_k)

where :math:`\text{cross}_k = x_k y_{k+1} - x_{k+1} y_k` (sign-canonicalised
to positive orientation). :math:`I_1 \ge I_2` and eigenvectors
:math:`\text{dir}_1, \text{dir}_2` come from eigendecomposition of
:math:`\begin{pmatrix}I_{xx} & I_{xy} \\ I_{xy} & I_{yy}\end{pmatrix}`, each
eigenvector's sign canonicalised so its largest-magnitude component is
positive.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: calc_principal_inertia
   :language: python

**GNDT setback construction**: for every disconnected piece of
``hull(filled).difference(filled)``:

.. math::

   \text{ratio}_1 = \frac{b_1}{L_1 + \varepsilon}, \qquad \text{ratio}_2 = \frac{b_2}{L_2 + \varepsilon}

where :math:`b_1, b_2` are that piece's own circumscribed-rectangle extents
along :math:`\text{dir}_1, \text{dir}_2`. The dominant piece/configuration
per building is the one maximising :math:`\min(\text{ratio}_1,
\text{ratio}_2)` across pieces. :math:`b` is whichever of :math:`b_1/b_2` is
the binding (smaller-ratio) one, and :math:`c` is the length of the
intersection of the solid footprint with a line through the setback piece's
centroid, cast perpendicular to :math:`b`'s own direction. Pieces with
compactness :math:`1 - A_{\text{piece}}/A_{\text{hull}} \le 0.001` are
discarded (treated as convex / no setback).

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: setback_gndt_metrics
   :language: python

**GNDT inscribed-circle "a" construction**: the largest circle
:math:`(c_x, c_y, r)` fitting inside the polygon is found, then boundary
points within a tolerance of the circle are projected onto
:math:`\text{dir}_1, \text{dir}_2`:

.. math::

   a_2 = \max(P \cdot \text{dir}_1) - \min(P \cdot \text{dir}_1), \qquad
   a_1 = \max(P \cdot \text{dir}_2) - \min(P \cdot \text{dir}_2)

(:math:`a_1` pairs with :math:`L_1`, measured along :math:`\text{dir}_2`,
:math:`a_2` pairs with :math:`L_2`, measured along :math:`\text{dir}_1`). If
there are at most two tangent points (plain rectangle case),
:math:`a_1 = a_2 = 2r`.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: max_inscribed_circle
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: main_element_a_lengths
   :language: python

**Polar second moment of area** (shoelace, ring-by-ring, holes subtracted
via the parallel-axis theorem):

.. math::

   I_z^{\text{ring}} = \left| \frac{1}{12}\sum_k \text{cross}_k \,
   (x_k^2 + x_kx_{k+1} + x_{k+1}^2 + y_k^2 + y_ky_{k+1} + y_{k+1}^2) \right|

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: ring_inertia_z
   :language: python

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: calc_inertia_z
   :language: python

**Undirected-axis angle fold** (used by ``bearing`` directly, and inside
``own_edge_orthogonality_deviation`` for ``ASCE7_parallelityAngle``):

.. math::

   \theta = \arccos\bigl(|\hat v_0 \cdot \hat v_1|\bigr) \in [0, \pi/2]

Same :math:`[0, \pi/2]` fold family as ``contactAngle`` and ``bearing``
above, applied here to compare undirected axes (a line has no inherent
"positive" direction), not to remove double-counted cancellation.
The motivation differs, the mechanism is the same.

.. literalinclude:: ../src/footprint_attributes/geometry.py
   :pyobject: angle_between_0_90
   :language: python
