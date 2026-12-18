Naming conventions
==================

Every column ``run()``, ``shape`` and ``position`` write follows one of the patterns below. The column
names are the same in the GeoDataFrame, the GeoPackage you save and the interactive maps.

Output columns
--------------

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Pattern or column
     - Meaning
   * - ``{NORM}_{param}``
     - One irregularity parameter of a code. ``NORM`` is ``EC8``, ``ASCE7``, ``CSCR2010``, ``GNDTII`` or
       ``NTC23``. Example: ``EC8_radiusRatio``.
   * - ``compliance_{NORM}_{param}``
     - Score of that parameter against the code's own limit, **0 to 100** (100 = within the limit, classes in
       between, such as ``skewed`` = 50 or GNDT-II ``B`` = 66, get partial scores).
   * - ``polsbyPopper``
     - Compactness 4πA / P², 0 to 1 (1 = circle). Code independent.
   * - ``convexHullIrregularity``
     - (hull area - footprint area) / footprint area. 0 for a convex shape, larger for deeper setbacks. Code independent.
   * - ``inertiaCircleRatio``
     - Polar moment of the circle of the same area over that of the footprint (1 for a circle, lower for elongated shapes). Code independent.
   * - ``slendernessBbox``, ``slendernessInertia``
     - Plan slenderness L1 / L2 (at least 1) with the box or the inertia axes. ``compliance_EC8_slenderness_*``
       scores them against the limit of 4.
   * - ``blockPosition``
     - Position in the block: ``isolated``, ``lateral``, ``corner``, ``confined`` or ``torque``.
   * - ``contactForce``
     - Resultant wall-contact force over the square root of the footprint area (grows with wall height).
   * - ``contactConfinementRatio``
     - Share of the contact force opposed by other forces, 0 to 1.
   * - ``contactAngularAcc``
     - Angular acceleration proxy of the contact forces.
   * - ``contactAngle``
     - Force-weighted angle between the wall forces and their resultant, in radians.
   * - ``contactHeight``
     - Building height in metres used for the contact forces (1 when no ``height_column``).
   * - ``bearing``
     - Direction of the weak axis, degrees clockwise from north, in [-90, 90].

The codes' parameters, by norm:

.. list-table::
   :header-rows: 1
   :widths: 18 82

   * - ``NORM``
     - ``param`` (column = ``NORM_param``)
   * - ``EC8``
     - ``eccentricityRatio`` (regular up to 0.30), ``radiusRatio`` (regular from 1.0), ``compactness`` (regular from 0.95)
   * - ``ASCE7``
     - ``setbackRatio`` (up to 0.20), ``holeRatio`` (up to 0.25), ``parallelityAngle`` (degrees, 5 regular, 10 skewed). The ratio limits are the ASCE 7 limits of Ureña-Pliego et al. 2026, Table 4
   * - ``CSCR2010``
     - ``eccentricityRatio`` (up to 0.05 regular, 0.25 moderate)
   * - ``GNDTII``
     - ``beta1_mainShapeSlenderness``, ``beta2_setbackRatio``, ``beta4_eccentricityRatio``,
       ``beta6_setbackSlenderness`` (grades A to D)
   * - ``NTC23``
     - ``setbackRatio`` (up to 0.40), ``holeRatio`` (up to 0.40), ``heightSlenderness`` (H / max(a1, a2), up to 2.5, an aspect ratio screen from NTC-23 9.3.6 and not a regularity rule, needs a height column, skipped without one)

Plan dimensions
---------------

``L1`` (longer) and ``L2`` (shorter) are plan dimensions in metres, ``dir1`` and ``dir2`` their unit vectors,
``a1``, ``a2``, ``b`` and ``c`` the main-shape and setback lengths. They are return values of the ``direction``
and ``shape`` helpers. The example notebooks keep them in notebook-local columns named ``<quantity>_<method>`` (``L1_bbox``,
``L2_inertia``, ``bearing_bbox``) where ``<method>`` is ``bbox`` or ``inertia``. These are not columns the package writes.

What you can ask for in ``config["columns"]``
---------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Entry
     - Columns
   * - ``"EC8"``, ``"ASCE7"``, ``"CSCR2010"``, ``"GNDTII"``, ``"NTC23"``
     - every parameter of the code and its ``compliance_*`` column
   * - ``"slenderness"``
     - ``slendernessBbox``, ``slendernessInertia`` and their compliance
   * - ``"position"``
     - ``blockPosition`` and the ``contact_*`` columns (computed together)
   * - ``"bearing"``
     - ``bearing``
   * - an exact column name
     - that column only, e.g. ``"EC8_eccentricityRatio"``, ``"polsbyPopper"``, ``"contactForce"``

Options in the names' scope
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Effect
   * - ``height_column``
     - Name of your height column (metres), used for the contact forces and the vertical slenderness. The
       package reads no other input column, so the source prefixes below do not apply to it.
   * - ``ec8_model``
     - ``"walls"`` (default) or ``"legacy"``: how the EC8 torsional radius is computed.
   * - ``wall_height``
     - Storey height of the hollow-box model, 3 m by default.

Source prefixes of the other packages
-------------------------------------

``footprint_attributes`` only needs geometry and, optionally, ``height``. Heights and years in the other
packages are named ``<source>_<quantity>`` with the prefixes ``survey_`` (field survey), ``cadaster_``
(cadaster), ``photo_``, ``vantor_``, ``overture_``, ``osm_``, ``gba_`` and ``microsoft_``. ``_height`` is
metres and ``_n_floors`` a count of floors. See the *Naming conventions* page of ``exposure_database``.
