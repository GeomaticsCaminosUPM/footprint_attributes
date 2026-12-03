# Changelog

## 1.1.1

- **Breaking, maps:** FancyFolium/folium and the MapLibre + deck.gl viewer are replaced by
  [fancymaps](https://github.com/GeomaticsCaminosUPM/fancymaps). `visualization.build_map(datasets, out_html)`
  writes one HTML file with a topic per concept, building sizes arrows, a Plots tab and a building popup.
  The `visualization` extra now installs fancymaps. `add_dimension_layers` and `add_direction_layers`
  are removed.
- **Breaking, column names:** words are joined in camelCase and an underscore only separates a
  prefix from the quantity. Renamed outputs: `polsby_popper` -> `polsbyPopper`,
  `convex_hull_irregularity` -> `convexHullIrregularity`, `inertia_circle_ratio` -> `inertiaCircleRatio`,
  `slenderness_bbox` / `slenderness_inertia` -> `slendernessBbox` / `slendernessInertia`
  (and `compliance_EC8_slendernessBbox` ...), `contact_force` -> `contactForce`,
  `contact_confinementRatio` -> `contactConfinementRatio`, `contact_angularAcc` -> `contactAngularAcc`,
  `contact_angle` -> `contactAngle`, `contact_height` -> `contactHeight`. Python function names are unchanged.
  The old names are not accepted as input.
- New `NTC23_heightSlenderness` (building height H over B = max(a1, a2), the larger main-shape width, limit 2.5; B is the smallest plan dimension of the structural system in NTC 2023 §9.3.6)
  and `compliance_NTC23_heightSlenderness`. It needs a height column (`height_column=`, default `"height"`)
  and is skipped without one. The Formulas page lists where each norm stands: EC8 §4.2.3.2(5) limits only the plan slenderness
  Lmax/Lmin <= 4 (already `slenderness*`), and CSCR only has wall-level ratios.
- The example notebooks split package imports from the configuration cell.

- New documentation page *Naming conventions* (`docs/naming.rst`): column patterns, value ranges, `config["columns"]` entries and options.

Changes the values of `EC8_radiusRatio`, `EC8_eccentricityRatio` and their `compliance_*`
columns. Recompute stored EC8 features when upgrading.

- **Breaking:** the EC8 torsional radius is now a length. The old proxy `r_t = sqrt(I_t / I_j)`
  divided two area moments (both in m^4), so `r_t` had no length units while `r_g` is in metres:
  `EC8_radiusRatio` fell like 1 / plan size (a square gave 0.69, 0.35, 0.17 and 0.09 at 5, 10, 20
  and 40 m) and the eccentricity ratio was not consistent either. Now, in the hollow-box model
  (slab and 3 m perimeter walls of the same thickness):
  - `r_t = sqrt(K_theta / K)` from the perimeter-wall stiffness (stiffness proportional to wall
    length, a wall only resists forces along itself, centre of stiffness = boundary centroid).
  - `l_s` is the radius of gyration of the floor mass (slab + walls) about the centre of mass.
  - `EC8_radiusRatio = min over directions of r(u) / l_s`, regular when **>= 1** as in EN 1998-1
    (`EC8_LIMITS` and the docs agree now).
  - `EC8_eccentricityRatio = max over directions of |e x u| / r(u)`, regular when <= 0.30.
  For a rectangle the code reproduces the closed forms (see the Formulas page).
- `shape.EC8(gdf, ec8_model="legacy")` reproduces the old values. `wall_height` (default 3 m)
  sets the storey height of the mass model.
- New `geometry.wall_stiffness`, `geometry.floor_radius_of_gyration` and
  `eccentricity.optimise_ec8_walls`. `direction.eccentricity.EC8` uses the same model.
- The example notebooks install `footprint-attributes` at `v1.1.1` (they pinned `v1.0.0`).
- The static documentation maps use the Esri light-gray basemap instead of OpenStreetMap tiles
  (`docs/docs_maps_and_plots.py`), and the EC8 radius ratio map and exceedance chart say "r_t / l_s >= 1.00".
- License changed from GPL-3.0-or-later to the European Union Public Licence
  v1.2 (EUPL-1.2), the license of the other repositories of the project.

## 1.1.0

Changes the values of `contact_confinementRatio` and some `blockPosition`
classes. Recompute stored position features when upgrading.

- **Breaking:** the position class column is renamed from `relativePosition`
  to `blockPosition` (and `position.relative_position()` to
  `position.block_position()`).
- **Breaking:** new `contact_confinementRatio`. Each wall force is reduced by
  the resultant projected on its own direction, clipped to [0, |f|], and the
  clipped values are summed and divided by the total force. Only walls
  pushed against by walls on the other side count: perpendicular walls (a
  corner) and several segments on the same side give 0, two opposite walls
  of lengths a and b give 2 min(a, b) / (a + b). The old ratio,
  (sum |f| - |sum f|) / sum |f|, gave 0.29 to two equal perpendicular walls
  and let an unopposed back wall hide a pair of opposite walls, so buildings
  touched on three sides could be classified as corners.
- **Breaking:** `minConfinement` default changes from 0.5 to 0.2.
- **Breaking:** the default contact `buffer` changes from 0 to 0.1 m, the value the
  documentation already described. With 0, touching footprints whose edges are not
  exactly collinear could lose most of a shared wall.
- Docs, interactive maps and figure file names say "block position" everywhere.
- `run(..., n_jobs=...)` computes shape indices in chunks and position in
  groups of touching buildings on several CPU cores (about 6x faster with
  8 workers). Shape indices and classes are identical to a serial run.
- Contact detection no longer fails with a GEOS "side location conflict" on nearly
  coincident edges (snap-rounding overlay as a fallback).
- EC8 radius ratio: the label direction of the compliance check is fixed.
- Fix of a circle-centre bug in `geometry.py`.

## 1.0.0

First release.
