"""
Low-level geometry primitives.

All functions here operate on Shapely objects or plain NumPy arrays.
They have no dependency on the rest of the package.

Naming conventions used throughout the package
-----------------------------------------------
- dir1, dir2  : unit vectors (length 1), dir1 always along L1 (longer side)
- L1          : longer plan dimension (m)
- L2          : shorter plan dimension (m)
- I1          : principal moment of inertia associated with dir1 (larger I)
- I2          : principal moment of inertia associated with dir2 (smaller I)
- bearing     : angle from geographic North (UTM +y) to dir2 (weak axis),
                clockwise positive, in degrees, range [-90, 90]
"""

from __future__ import annotations

import heapq
import math

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from packaging.version import Version
from shapely.geometry import LineString, Point, Polygon


# ─────────────────────────────────────────────────────────────────────────────
# CRS helpers
# ─────────────────────────────────────────────────────────────────────────────


def ensure_projected(
    gdf: gpd.GeoDataFrame | gpd.GeoSeries,
) -> gpd.GeoDataFrame | gpd.GeoSeries:
    """Return *gdf* in a projected CRS (UTM estimate if needed).

    Args:
        gdf: Input GeoDataFrame or GeoSeries.

    Returns:
        The same object guaranteed to have a projected CRS.
    """
    if not gdf.crs.is_projected:
        return gdf.to_crs(gdf.geometry.estimate_utm_crs())
    return gdf


def to_gdf(geoms: gpd.GeoDataFrame | gpd.GeoSeries) -> gpd.GeoDataFrame:
    """Ensure *geoms* is a GeoDataFrame with a clean integer index.

    Args:
        geoms: GeoDataFrame or GeoSeries.

    Returns:
        GeoDataFrame with integer index starting at 0.
    """
    geoms = geoms.copy().reset_index(drop=True)
    if isinstance(geoms, gpd.GeoSeries):
        geoms = gpd.GeoDataFrame(geometry=geoms, crs=geoms.crs)
    return geoms


def fill_holes(gs: gpd.GeoSeries) -> gpd.GeoSeries:
    """Return a GeoSeries with interior rings (holes / courtyards) removed.

    Args:
        gs: GeoSeries of Polygon geometries.

    Returns:
        GeoSeries where every geometry is the exterior ring only.
    """
    return gs.apply(lambda g: Polygon(g.exterior))


# ─────────────────────────────────────────────────────────────────────────────
# Angle helpers (scalar, operate on numpy arrays)
# ─────────────────────────────────────────────────────────────────────────────


def angle_between_0_90(v0: np.ndarray, v1: np.ndarray) -> float:
    """Unsigned angle between two 2-D vectors, folded to [0, π/2].

    Returns 0 when either vector is zero.

    Args:
        v0: First 2-D vector (need not be unit).
        v1: Second 2-D vector (need not be unit).

    Returns:
        Angle in radians, range [0, π/2].
    """
    n0, n1 = np.linalg.norm(v0), np.linalg.norm(v1)
    if n0 == 0 or n1 == 0:
        return 0.0
    dot = float(np.clip(np.dot(v0 / n0, v1 / n1), -1.0, 1.0))
    return float(np.arccos(abs(dot)))


def polygon_edge_orientations(geom) -> list[tuple[float, float]]:
    """(orientation_radians, length) for every edge of every ring (exterior
    plus any interiors/holes) of a Polygon or MultiPolygon.

    Args:
        geom: A shapely Polygon or MultiPolygon, in a projected (metric) CRS.

    Returns:
        A list of (orientation, length) pairs, one per edge, skipping any
        zero-length edge (duplicate consecutive vertices). Orientation is in
        radians, unfolded (raw `atan2`), since the caller decides how to
        fold it.
    """
    polys = list(geom.geoms) if hasattr(geom, "geoms") else [geom]
    edges: list[tuple[float, float]] = []
    for poly in polys:
        rings = [poly.exterior, *poly.interiors]
        for ring in rings:
            coords = list(ring.coords)
            for (x0, y0), (x1, y1) in zip(coords[:-1], coords[1:]):
                dx, dy = x1 - x0, y1 - y0
                length = float(np.hypot(dx, dy))
                if length > 0:
                    edges.append((float(np.arctan2(dy, dx)), length))
    return edges


def own_edge_orthogonality_deviation(geom) -> float | None:
    """Per-building measure of how far a polygon's own edges are from
    forming a rectilinear frame (two directions 90 degrees apart), ASCE 7
    "nonparallel systems" irregularity is about a building's own
    lateral-force-resisting elements not being mutually orthogonal, which is
    a property of the building's shape alone, not of its neighbours or the
    surrounding urban fabric.

    Method: take every edge of the polygon (all rings), weighted by length
    (a real long wall segment says more about the building's frame than a
    tiny digitization-noise edge). Find the polygon's own dominant edge
    direction via an angle-doubling trick (`4*theta` circular mean, once
    for the 180° undirected-edge fold, once for the 90° rectangle-symmetry
    fold, folded back by dividing by 4), then report the
    length-weighted mean deviation of every edge from that dominant
    direction, folded to [0, 45] degrees (0 = a clean rectangle or
    orthogonal L/T/U-shape; higher = edges genuinely skewed relative to each
    other, e.g. a trapezoidal or rhomboid footprint).

    This is purely a function of the one polygon, no dataset-wide or
    neighbourhood reference direction is used or needed.

    Args:
        geom: A shapely Polygon or MultiPolygon, in a projected (metric) CRS.

    Returns:
        Degrees in [0, 45], or None if the geometry has no measurable edges.
    """
    edges = polygon_edge_orientations(geom)
    if not edges:
        return None

    thetas = np.array([e[0] for e in edges])
    lengths = np.array([e[1] for e in edges])
    total_length = lengths.sum()
    if total_length <= 0:
        return None

    weights = lengths / total_length
    c = float(np.sum(weights * np.cos(4.0 * thetas)))
    s = float(np.sum(weights * np.sin(4.0 * thetas)))
    if abs(c) < 1e-12 and abs(s) < 1e-12:
        # No resolvable dominant edge direction (e.g. a near-circular or
        # highly irregular polygon) -- can't measure orthogonality deviation
        # meaningfully as a single number; treat as maximally irregular.
        return 45.0

    dominant_theta = np.arctan2(s, c) / 4.0
    dominant_vec = np.array([np.cos(dominant_theta), np.sin(dominant_theta)])

    deviations = np.empty(len(edges))
    for i, theta in enumerate(thetas):
        edge_vec = np.array([np.cos(theta), np.sin(theta)])
        angle = np.degrees(angle_between_0_90(dominant_vec, edge_vec))
        deviations[i] = min(angle, 90.0 - angle)

    return float(np.sum(weights * deviations))


def angle_signed(v0: np.ndarray, v1: np.ndarray) -> float:
    """Signed angle from *v0* to *v1*, range (-π, π].

    Args:
        v0: Reference vector.
        v1: Target vector.

    Returns:
        Signed angle in radians.
    """
    _v0 = v0 / np.linalg.norm(v0)
    _v1 = v1 / np.linalg.norm(v1)
    dot = float(np.clip(np.dot(_v0, _v1), -1.0, 1.0))
    cross = float(_v0[0] * _v1[1] - _v0[1] * _v1[0])
    return float(np.arctan2(cross, dot))


def bearing_from_dir(dir_vec: np.ndarray) -> float:
    """Convert a UTM 2-D direction vector to a geographic bearing (degrees).

    Bearing is measured clockwise from geographic North (+y in UTM) to the
    vector, restricted to [-90, 90] by folding (axes are undirected).

    Args:
        dir_vec: 2-D unit vector (x, y) in UTM coordinates.

    Returns:
        Bearing in degrees, range [-90, 90].
    """
    # arctan2(x, y) gives clockwise angle from +y (North)
    angle_rad = np.arctan2(dir_vec[0], dir_vec[1])
    # Normalise to [-π, π]
    angle_rad = (angle_rad + np.pi) % (2 * np.pi) - np.pi
    # Fold to [-π/2, π/2]  (axis symmetry)
    if angle_rad > np.pi / 2:
        angle_rad -= np.pi
    if angle_rad < -np.pi / 2:
        angle_rad += np.pi
    return float(np.degrees(angle_rad))


def normalize_vec(v: np.ndarray) -> np.ndarray:
    """Return a unit vector in the direction of *v*.

    Args:
        v: 2-D vector (may have any magnitude ≠ 0).

    Returns:
        Unit vector.

    Raises:
        ValueError: If *v* is the zero vector.
    """
    n = np.linalg.norm(v)
    if n == 0:
        raise ValueError("Cannot normalise a zero vector.")
    return v / n


# ─────────────────────────────────────────────────────────────────────────────
# Inertia calculations (single polygon → scalar)
# ─────────────────────────────────────────────────────────────────────────────


def validate_geodataframe(gdf: gpd.GeoDataFrame, *, context: str = "") -> None:
    """Raise a descriptive error if *gdf* contains invalid or multi-part geometries.

    All public-facing functions in this package call this before doing any
    computation.  Catching problems early produces a clear error message rather
    than a confusing shape mismatch or silent wrong result later.

    Args:
        gdf:     GeoDataFrame to check.
        context: Optional caller name shown in the error message.

    Raises:
        ValueError: If any geometry is None, empty, invalid (self-intersecting
            etc.), or a MultiPolygon / GeometryCollection.
    """
    prefix = f"[{context}] " if context else ""

    geoms = gdf.geometry

    # --- null / missing ---
    null_mask = geoms.isna()
    if null_mask.any():
        bad = list(gdf.index[null_mask])
        raise ValueError(
            f"{prefix}Found {null_mask.sum()} null geometry/geometries at "
            f"index positions {bad[:10]}{'…' if len(bad) > 10 else ''}. "
            "Remove or repair before calling footprint_attributes functions."
        )

    # --- empty ---
    empty_mask = geoms.is_empty
    if empty_mask.any():
        bad = list(gdf.index[empty_mask])
        raise ValueError(
            f"{prefix}Found {empty_mask.sum()} empty geometry/geometries at "
            f"index positions {bad[:10]}{'…' if len(bad) > 10 else ''}. "
            "Remove or repair before calling footprint_attributes functions."
        )

    # --- multi-part / non-polygon ---
    geom_types = geoms.geom_type
    bad_type_mask = ~geom_types.isin(["Polygon"])
    if bad_type_mask.any():
        bad = list(gdf.index[bad_type_mask])
        types_found = geom_types[bad_type_mask].unique().tolist()
        raise ValueError(
            f"{prefix}Found non-Polygon geometry types {types_found} at "
            f"index positions {bad[:10]}{'…' if len(bad) > 10 else ''}. "
            "Explode MultiPolygons with gdf.explode(index_parts=False) and "
            "keep only Polygon rows before calling footprint_attributes functions."
        )

    # --- invalid (self-intersecting etc.) ---
    invalid_mask = ~geoms.is_valid
    if invalid_mask.any():
        bad = list(gdf.index[invalid_mask])
        raise ValueError(
            f"{prefix}Found {invalid_mask.sum()} invalid (e.g. self-intersecting) "
            f"geometry/geometries at index positions {bad[:10]}{'…' if len(bad) > 10 else ''}. "
            "Repair with gdf.geometry = gdf.geometry.make_valid() before calling "
            "footprint_attributes functions."
        )


def cast(
    collection: gpd.GeoDataFrame | gpd.GeoSeries | np.ndarray | list | shapely.Geometry,
) -> np.ndarray:
    """Cast a geometry collection to a NumPy array of Shapely objects.

    Args:
        collection: A GeoDataFrame/GeoSeries, a list/array of Shapely
            geometries, or a single Shapely geometry.

    Returns:
        1-D NumPy array of Shapely geometry objects.
    """
    if Version(shapely.__version__) < Version("2"):
        raise ImportError("Shapely >= 2.0 is required.")
    if isinstance(collection, (gpd.GeoSeries, gpd.GeoDataFrame)):
        return np.asarray(collection.geometry.array)
    if isinstance(collection, (np.ndarray, list)):
        return np.asarray(collection)
    return np.array([collection])


def ring_inertia_z(polygon: shapely.Geometry) -> float:
    """Polar second moment of area (I_z) of a single ring about its centroid.

    Uses the shoelace formula for arbitrary polygons.

    Args:
        polygon: A simple (one-ring) Shapely Polygon.

    Returns:
        Unsigned I_z value (m⁴ when coordinates are in metres).
    """
    coords = shapely.get_coordinates(polygon)
    cx, cy = shapely.get_coordinates(shapely.centroid(polygon))[0]
    pts = coords - np.array([cx, cy])
    cross = pts[:-1, 0] * pts[1:, 1] - pts[1:, 0] * pts[:-1, 1]
    quad = (
        pts[1:, 0] ** 2
        + pts[1:, 0] * pts[:-1, 0]
        + pts[:-1, 0] ** 2
        + pts[1:, 1] ** 2
        + pts[1:, 1] * pts[:-1, 1]
        + pts[:-1, 1] ** 2
    )
    return float(np.abs(np.sum(cross * quad) / 12))


def calc_inertia_z(
    collection: gpd.GeoDataFrame | gpd.GeoSeries | np.ndarray | list | shapely.Geometry,
) -> np.ndarray:
    """Polar second moment of area (I_z) for each geometry in *collection*.

    Handles multi-part geometries and interior rings (holes) via the
    parallel-axis theorem, subtracting hole contributions.

    Args:
        collection: GeoDataFrame, GeoSeries, list, or array of Shapely Polygons.

    Returns:
        1-D NumPy array with one I_z per geometry (m⁴).
    """
    ga = cast(collection)
    parts, coll_ix = shapely.get_parts(ga, return_index=True)
    rings, ring_ix = shapely.get_rings(parts, return_index=True)
    coll_ix = np.repeat(coll_ix, shapely.get_num_interior_rings(parts) + 1)

    poly_rings = shapely.polygons(rings)
    is_ext = np.zeros_like(coll_ix, dtype=bool)
    is_ext[0] = True
    is_ext[1:] = ring_ix[1:] != ring_ix[:-1]

    df = gpd.GeoDataFrame(
        dict(coll_ix=coll_ix, ring_ix=ring_ix, is_ext=is_ext),
        geometry=poly_rings,
    )
    df["moa"] = df.geometry.apply(ring_inertia_z)
    df["sign"] = (1 - df["is_ext"].astype(int) * 2) * -1
    orig_centroids = shapely.centroid(ga)
    df["coll_centroid"] = orig_centroids[coll_ix]
    df["radius"] = shapely.distance(
        shapely.centroid(df.geometry.values), df["coll_centroid"].values
    )
    # groupby only produces a row for indices that appear in coll_ix.  Empty
    # geometries are skipped by get_parts, so their index never appears and
    # the raw .values would be shorter than the input.  Reindexing to the full
    # range guarantees one value per input geometry (0.0 for any empties).
    per_geom = (
        df.groupby("coll_ix")
        .apply(
            lambda g: np.sum(g["moa"] + g["sign"] * (g["radius"] ** 2)),
            include_groups=False,
        )
        .reindex(range(len(ga)), fill_value=0.0)
    )
    return per_geom.values


# ─────────────────────────────────────────────────────────────────────────────
# Principal inertia (2×2 tensor)
# ─────────────────────────────────────────────────────────────────────────────


def calc_principal_inertia(
    geoms: gpd.GeoSeries | gpd.GeoDataFrame,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute principal moments and eigenvectors of each footprint.

    Uses the exact closed-form polygon second-moment-of-area formulas
    (``Ixx = ∫y²dA``, ``Iyy = ∫x²dA``, ``Pxy = ∫xy dA``, via the shoelace
    identity, the same family as :func:`ring_inertia_z`'s polar moment),
    evaluated about the polygon's own centroid. This is *exact* for any
    simple polygon, not an approximation: a previous version summed
    ``x²``/``y²``/``xy`` over the polygon's *vertices* (a discrete
    point-mass tensor of the vertex coordinates), which is not the
    continuous area integral the paper defines and gave visibly wrong
    principal axes even for a plain rectangle.

    Args:
        geoms: GeoSeries or GeoDataFrame of Polygon geometries.

    Returns:
        ``(I1, dir1, I2, dir2)`` where:
        - I1, I2: (N,) arrays of principal moments (I1 ≥ I2).
        - dir1, dir2: (N, 2) arrays of unit eigenvectors.
    """
    validate_geodataframe(geoms, context="calc_principal_inertia")
    if isinstance(geoms, gpd.GeoDataFrame):
        geoms = geoms.geometry
    n = len(geoms)
    I1_arr = np.zeros(n)
    I2_arr = np.zeros(n)
    dir1 = np.zeros((n, 2))
    dir2 = np.zeros((n, 2))

    for i, poly in enumerate(geoms):
        coords = shapely.get_coordinates(poly)
        cx, cy = shapely.get_coordinates(shapely.centroid(poly))[0]
        pts = coords - np.array([cx, cy])

        x0, y0 = pts[:-1, 0], pts[:-1, 1]
        x1, y1 = pts[1:, 0], pts[1:, 1]
        cross = x0 * y1 - x1 * y0
        if cross.sum() < 0:
            # Enforce a consistent (CCW) orientation so Ixx/Iyy come out
            # positive and Pxy has the correct sign, regardless of the
            # input ring's winding order.
            cross = -cross

        Ixx = np.sum(cross * (y0**2 + y0 * y1 + y1**2)) / 12.0
        Iyy = np.sum(cross * (x0**2 + x0 * x1 + x1**2)) / 12.0
        Pxy = np.sum(cross * (x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0)) / 24.0
        Ixy = -Pxy  # matches the [[Ixx, Ixy], [Ixy, Iyy]] tensor convention below

        # Eigenvalues and eigenvectors
        evals, evecs = np.linalg.eigh(np.array([[Ixx, Ixy], [Ixy, Iyy]]))
        idx = np.argsort(evals)[::-1]  # Descending order
        I1_arr[i] = evals[idx[0]]
        I2_arr[i] = evals[idx[1]]
        v1 = evecs[:, idx[0]]
        v2 = evecs[:, idx[1]]
        # eigh's sign for each eigenvector is arbitrary (an axis has no
        # inherent direction), so without a fixed convention the same
        # physical axis can come back pointing to either corner from one
        # call to the next. Canonicalise by flipping so the largest-
        # magnitude component is positive (the same convention used by
        # e.g. scikit-learn's PCA sign-flip) -- this makes dir1/dir2 stable
        # and lets them be compared/plotted directly against direction.bbox.
        if v1[np.argmax(np.abs(v1))] < 0:
            v1 = -v1
        if v2[np.argmax(np.abs(v2))] < 0:
            v2 = -v2
        dir1[i] = v1
        dir2[i] = v2

    return I1_arr, dir1, I2_arr, dir2


# ─────────────────────────────────────────────────────────────────────────────
# Bounding box and rectangle projection
# ─────────────────────────────────────────────────────────────────────────────


def min_bounding_box(
    gdf: gpd.GeoDataFrame | gpd.GeoSeries,
) -> tuple[list, np.ndarray, list, np.ndarray]:
    """Minimum rotated bounding box for each footprint.

    Uses Shapely's exact ``minimum_rotated_rectangle`` (rotating calipers
    over the convex hull's own edges), not a fixed-step angle scan: a
    coarse grid search (the previous implementation here used 1-degree
    steps) snaps to whichever grid angle happens to minimise area, which
    is normally off by a fraction of a degree from the footprint's own
    true wall direction. That's enough, over a long/thin footprint, to
    make a hull-vs-footprint "setback" gap (see :func:`setback_gndt_metrics`)
    balloon into a many-metres-wide sliver running almost the whole
    building length, most visible on elongated buildings, and only in
    this ``bbox`` axis convention, since :func:`inertia_side_lengths`'s
    principal-axis calculation is closed-form and has no such grid to snap
    to.

    Args:
        gdf: GeoDataFrame or GeoSeries of Polygon geometries (projected CRS).

    Returns:
        ``(L1, dir1, L2, dir2)`` where L1 ≥ L2 are side lengths and
        dir1, dir2 are unit vectors.
    """
    validate_geodataframe(gdf, context="min_bounding_box")
    if isinstance(gdf, gpd.GeoDataFrame):
        geoms = gdf.geometry
    else:
        geoms = gdf
    n = len(geoms)
    L1_list = []
    L2_list = []
    dir1 = np.zeros((n, 2))
    dir2 = np.zeros((n, 2))

    for i, poly in enumerate(geoms):
        mrr = poly.minimum_rotated_rectangle
        coords = shapely.get_coordinates(mrr)
        if len(coords) < 4:
            # Degenerate (near-zero-area) footprint: fall back to axis-aligned.
            l1, l2 = 1.0, 1.0
            d1, d2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
        else:
            edge1 = coords[1] - coords[0]
            edge2 = coords[2] - coords[1]
            l1, l2 = float(np.linalg.norm(edge1)), float(np.linalg.norm(edge2))
            d1 = edge1 / l1 if l1 > 0 else np.array([1.0, 0.0])
            d2 = edge2 / l2 if l2 > 0 else np.array([0.0, 1.0])
            if l2 > l1:
                l1, l2 = l2, l1
                d1, d2 = d2, d1

        L1_list.append(l1)
        L2_list.append(l2)
        dir1[i] = d1
        dir2[i] = d2

    return L1_list, dir1, L2_list, dir2


def circumscribed_rectangle_lengths(
    gdf: gpd.GeoDataFrame | gpd.GeoSeries,
    dir1: np.ndarray,
    dir2: np.ndarray,
) -> tuple[list, list]:
    """Project footprints onto given axes to get L1, L2.

    Args:
        gdf: GeoDataFrame or GeoSeries (projected CRS).
        dir1: (N, 2) unit vectors for L1 axis.
        dir2: (N, 2) unit vectors for L2 axis.

    Returns:
        ``(L1_list, L2_list)`` lists of lengths per building.
    """
    validate_geodataframe(gdf, context="circumscribed_rectangle_lengths")
    if isinstance(gdf, gpd.GeoDataFrame):
        geoms = gdf.geometry.values
    else:
        geoms = gdf.values
    L1_list = []
    L2_list = []

    for i, poly in enumerate(geoms):
        coords = shapely.get_coordinates(poly)
        proj1 = np.dot(coords, dir1[i])
        proj2 = np.dot(coords, dir2[i])
        L1 = proj1.max() - proj1.min()
        L2 = proj2.max() - proj2.min()
        L1_list.append(L1)
        L2_list.append(L2)

    return L1_list, L2_list


def inertia_side_lengths(
    I1: np.ndarray,
    I2: np.ndarray,
    area: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Average plan side lengths from principal moments (paper eqs. 2-3).

    ``slenderness = sqrt(I1 / I2)``; the side length perpendicular to the I1
    axis (i.e. running along the I2 eigenvector, the geometrically longer
    side) is ``sqrt(area * slenderness)``; the other side is ``area`` divided
    by that length. For a true rectangle with sides ``a > b``,
    ``I1 = (1/12) b a^3``, ``I2 = (1/12) a b^3``, so this reduces exactly to
    ``L1 = a``, ``L2 = b``. For non-rectangular footprints this is an
    *average* side length, not a measured projection.

    Args:
        I1: (N,) larger principal moments.
        I2: (N,) smaller principal moments.
        area: (N,) footprint areas.

    Returns:
        ``(L1, L2)`` arrays, the longer and shorter average side lengths.
    """
    slenderness = np.sqrt(I1 / (I2 + 1e-30))
    L1 = np.sqrt(area * slenderness)
    L2 = area / (L1 + 1e-30)
    return L1, L2


def largest_convex_hull_gap_area(geoms: gpd.GeoSeries | gpd.GeoDataFrame) -> np.ndarray:
    """Area of the single largest setback for each footprint (paper compactness).

    Per the paper: compactness is found by taking the set difference between
    the (hole-filled) footprint and its convex hull, measuring the area of
    each resulting disconnected piece, and keeping the *largest* one, not
    the sum of all of them.

    Args:
        geoms: GeoSeries or GeoDataFrame of Polygon geometries.

    Returns:
        (N,) array with the area of the largest hull-minus-footprint
        component per building (0.0 if the footprint is already convex).
    """
    validate_geodataframe(geoms, context="largest_convex_hull_gap_area")
    if isinstance(geoms, gpd.GeoDataFrame):
        geoms = geoms.geometry

    filled = fill_holes(geoms)
    hull = filled.convex_hull
    gaps = hull.difference(filled)

    def _largest_part_area(g: shapely.Geometry | None) -> float:
        """Area of *g*'s largest part (0.0 for ``None``/empty)."""
        if g is None or g.is_empty:
            return 0.0
        if hasattr(g, "geoms"):
            return max((p.area for p in g.geoms), default=0.0)
        return g.area

    return np.array([_largest_part_area(g) for g in gaps])


# ─────────────────────────────────────────────────────────────────────────────
# Setback and hole metrics
# ─────────────────────────────────────────────────────────────────────────────


def max_hole_area_ratio(
    gdf: gpd.GeoDataFrame,
    min_area_fraction: float = 0.001,
) -> list[float]:
    """Ratio of largest hole to filled (solid) area for each footprint.

    Args:
        gdf: GeoDataFrame of building footprints.
        min_area_fraction: Minimum fractional area to consider a hole.

    Returns:
        List of hole-area ratios (0–1).
    """
    validate_geodataframe(gdf, context="max_hole_area_ratio")
    exterior = fill_holes(gdf.geometry)
    ratios = []
    for i, poly in enumerate(gdf.geometry):
        filled_area = exterior.iloc[i].area
        if filled_area < 1e-12:
            ratios.append(0.0)
            continue
        hole_area = filled_area - poly.area
        if filled_area * min_area_fraction > hole_area:
            ratios.append(0.0)
        else:
            ratios.append(hole_area / filled_area)
    return ratios


def setback_gndt_metrics(
    gdf: gpd.GeoDataFrame,
    L1: np.ndarray,
    dir1: np.ndarray,
    L2: np.ndarray,
    dir2: np.ndarray,
    min_length: float = 0.0,
    min_area_fraction: float = 0.001,
    full_output: bool = False,
) -> (
    tuple[list[float], list[float], list[float]]
    | tuple[
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
        list[float],
    ]
):
    """GNDT-style dual-configuration setback metrics per building.

    For every disconnected setback piece (``hull.difference(footprint)``),
    the piece's own circumscribed-rectangle extents ``b1`` (along *dir1*)
    and ``b2`` (along *dir2*) are computed. Per the paper: *"a and b must be
    measured along the same direction [as L]... this results in two
    possible configurations: either (L1, a1, b1) or (L2, a2, b2). For
    beta2 = b/L, use the minimum between b1/L1 and b2/L2."* This function
    picks, across all setback pieces, whichever single piece/configuration
    minimises ``b/L``, and additionally measures ``c``: the true
    protrusion width of the *solid* footprint (not just the setback piece)
    measured perpendicular to that winning ``b``, via a ray cast through
    the piece's centroid.

    Args:
        gdf: GeoDataFrame of building footprints (projected CRS).
        L1: (N,) footprint extents along *dir1* (the L1/longer axis).
        dir1: (N, 2) unit vectors for the L1 axis.
        L2: (N,) footprint extents along *dir2* (the L2/shorter axis).
        dir2: (N, 2) unit vectors for the L2 axis.
        min_length: Minimum setback side length (m) to be considered.
        min_area_fraction: Minimum fractional setback area to be considered.
        full_output: If ``True``, additionally return the dominant setback
            piece's own ``b1``, ``b2`` (both configurations, not just the
            winning one) and its centroid ``(cx, cy)``: useful for
            visualising both candidate setback rectangles, e.g. as arrows.

    Returns:
        ``(ratio, b, c)`` lists, one entry per building (or
        ``(ratio, b, c, b1, b2, cx, cy)`` if ``full_output=True``):

        - ``ratio``: ``min(b1/L1, b2/L2)`` for the dominant setback (the
          value to use directly for beta2/setback_ratio); 0 for convex
          footprints.
        - ``b``: the winning configuration's own b1 or b2 (m); 0 if convex.
        - ``c``: protrusion width of the solid footprint perpendicular to
          ``b`` (m), for beta6 = c/b; 0 if convex.
        - ``b1``, ``b2`` (only if ``full_output``): the dominant setback
          piece's own extents along *dir1*/*dir2*; 0 if convex.
        - ``cx``, ``cy`` (only if ``full_output``): the dominant setback
          piece's centroid; the footprint's own centroid if convex.
    """
    validate_geodataframe(gdf, context="setback_gndt_metrics")
    gdf = ensure_projected(gdf).reset_index(drop=True)
    exterior = fill_holes(gdf.geometry)

    sb_geom = exterior.convex_hull.difference(exterior)
    sb = gpd.GeoDataFrame(
        {
            "orig_id": np.arange(len(gdf)),
            "footprint_no_holes": exterior.values,
            "L1": np.asarray(L1, dtype=float),
            "L2": np.asarray(L2, dtype=float),
            "d1x": dir1[:, 0],
            "d1y": dir1[:, 1],
            "d2x": dir2[:, 0],
            "d2y": dir2[:, 1],
        },
        geometry=sb_geom.values,
        crs=gdf.crs,
    ).explode("geometry", ignore_index=True)

    sb["compact"] = (
        1 - sb["footprint_no_holes"].area / sb["footprint_no_holes"].convex_hull.area
    )
    sb.loc[sb["compact"] <= min_area_fraction, "geometry"] = Polygon()

    non_empty = sb[~sb.geometry.is_empty]
    if len(non_empty) == 0:
        zeros = [0.0] * len(gdf)
        if full_output:
            fallback_cx = gdf.geometry.centroid.x.tolist()
            fallback_cy = gdf.geometry.centroid.y.tolist()
            return (
                zeros,
                list(zeros),
                list(zeros),
                list(zeros),
                list(zeros),
                fallback_cx,
                fallback_cy,
            )
        return zeros, list(zeros), list(zeros)

    _d1 = np.column_stack([non_empty["d1x"].values, non_empty["d1y"].values])
    _d2 = np.column_stack([non_empty["d2x"].values, non_empty["d2y"].values])
    b1_list, b2_list = circumscribed_rectangle_lengths(non_empty, _d1, _d2)

    sb["b1"] = 0.0
    sb["b2"] = 0.0
    sb.loc[~sb.geometry.is_empty, "b1"] = b1_list
    sb.loc[~sb.geometry.is_empty, "b2"] = b2_list
    sb.loc[(sb["b1"] < min_length) | (sb["b2"] < min_length), ["b1", "b2"]] = 0.0

    sb["ratio1"] = sb["b1"] / (sb["L1"] + 1e-12)
    sb["ratio2"] = sb["b2"] / (sb["L2"] + 1e-12)
    sb["ratio"] = np.minimum(sb["ratio1"], sb["ratio2"])
    idx = sb.groupby("orig_id")["ratio"].idxmax()
    dominant = sb.loc[idx].copy().reset_index(drop=True)

    # For each dominant setback, measure c perpendicular to the winning b.
    # The winning config is whichever of ratio1/ratio2 is the (smaller)
    # binding one, NOT whichever of b1/b2 is numerically larger (b1/b2 alone
    # ignores that L1 != L2 in general).
    b_values = []
    c_values = []
    cx_values = []
    cy_values = []
    for _, row in dominant.iterrows():
        if row.geometry.is_empty:
            b_values.append(0.0)
            c_values.append(0.0)
            cx_values.append(np.nan)
            cy_values.append(np.nan)
            continue
        if row["ratio1"] <= row["ratio2"]:
            b = row["b1"]
            perp = np.array([row["d2x"], row["d2y"]])  # perpendicular to b1 -> dir2
        else:
            b = row["b2"]
            perp = np.array([row["d1x"], row["d1y"]])  # perpendicular to b2 -> dir1
        b_values.append(float(b))

        # Cast a line through the setback centroid in perp direction
        cx, cy = row.geometry.centroid.x, row.geometry.centroid.y
        cx_values.append(float(cx))
        cy_values.append(float(cy))
        diag = np.hypot(
            row["footprint_no_holes"].bounds[2] - row["footprint_no_holes"].bounds[0],
            row["footprint_no_holes"].bounds[3] - row["footprint_no_holes"].bounds[1],
        )
        line = LineString(
            [
                (cx - perp[0] * (diag + 1), cy - perp[1] * (diag + 1)),
                (cx + perp[0] * (diag + 1), cy + perp[1] * (diag + 1)),
            ]
        )
        intersec = row["footprint_no_holes"].intersection(line)
        # Find the segment closest to the setback centroid
        parts = list(intersec.geoms) if hasattr(intersec, "geoms") else [intersec]
        pt_c = Point(cx, cy)
        closest = min(parts, key=lambda g: g.centroid.distance(pt_c), default=None)
        c_values.append(float(closest.length) if closest is not None else 0.0)

    dominant["b"] = b_values
    dominant["c"] = c_values
    dominant["cx"] = cx_values
    dominant["cy"] = cy_values
    out = pd.DataFrame({"orig_id": np.arange(len(gdf))}).merge(
        dominant[["orig_id", "ratio", "b", "c", "b1", "b2", "cx", "cy"]],
        on="orig_id",
        how="left",
    )
    out[["ratio", "b", "c", "b1", "b2"]] = out[["ratio", "b", "c", "b1", "b2"]].fillna(
        0.0
    )

    if not full_output:
        return list(out["ratio"]), list(out["b"]), list(out["c"])

    # Rows with no setback (or whose only setback was filtered out) have no
    # meaningful centroid -- fall back to the footprint's own centroid so
    # callers always get a usable anchor point (e.g. for drawing an arrow).
    footprint_centroid = gdf.geometry.centroid
    missing_cx = out["cx"].isna()
    out.loc[missing_cx, "cx"] = footprint_centroid.x.values[missing_cx.values]
    out.loc[missing_cx, "cy"] = footprint_centroid.y.values[missing_cx.values]

    return (
        list(out["ratio"]),
        list(out["b"]),
        list(out["c"]),
        list(out["b1"]),
        list(out["b2"]),
        list(out["cx"]),
        list(out["cy"]),
    )


# ─────────────────────────────────────────────────────────────────────────────
# GNDT 'a' — inscribed-circle main-element construction
# ─────────────────────────────────────────────────────────────────────────────


_SQRT2 = math.sqrt(2.0)


def _polygon_ring_edges(polygon: Polygon) -> list[tuple[float, float, float, float]]:
    """``(x1, y1, x2, y2)`` for every edge of every ring (exterior + holes)
    of *polygon*, as a plain list of Python-float tuples, computed once
    per polygon so the inner search loop of :func:`max_inscribed_circle`
    never touches Shapely (or builds a ``Point``) again.

    Plain Python floats/tuples, not a NumPy array: building footprints
    typically have well under a hundred vertices, and at that size NumPy's
    per-call dispatch overhead costs more than it saves versus a plain
    Python loop, confirmed by direct benchmarking (~5x faster on the
    San Jose pilot dataset), which is why this isn't vectorised.
    """
    rings = [list(polygon.exterior.coords)]
    rings.extend(list(ring.coords) for ring in polygon.interiors)
    edges = []
    for ring in rings:
        edges.extend(
            (ring[i][0], ring[i][1], ring[i + 1][0], ring[i + 1][1])
            for i in range(len(ring) - 1)
        )
    return edges


def _signed_dist_to_boundary(
    px: float, py: float, edges: list[tuple[float, float, float, float]]
) -> float:
    """Signed distance from ``(px, py)`` to the polygon boundary described
    by *edges* (positive if inside, negative if outside).

    A plain point-to-segment distance (minimised over every edge) for the
    magnitude, and the standard even-odd ray-casting rule (which handles
    holes correctly when every ring's edges are tested together) for the
    sign, computed from the precomputed edge list, with no Shapely
    object allocated per query.
    """
    best_dist_sq = math.inf
    crossings = 0
    for x1, y1, x2, y2 in edges:
        dx, dy = x2 - x1, y2 - y1
        len_sq = dx * dx + dy * dy
        if len_sq > 0:
            t = ((px - x1) * dx + (py - y1) * dy) / len_sq
            t = 0.0 if t < 0.0 else (1.0 if t > 1.0 else t)
        else:
            t = 0.0
        proj_x, proj_y = x1 + t * dx, y1 + t * dy
        ddx, ddy = px - proj_x, py - proj_y
        dist_sq = ddx * ddx + ddy * ddy
        if dist_sq < best_dist_sq:
            best_dist_sq = dist_sq

        if (y1 > py) != (y2 > py):
            x_intersect = x1 + (py - y1) * dx / (dy if dy != 0 else 1.0)
            if px < x_intersect:
                crossings += 1

    dist = math.sqrt(best_dist_sq)
    return dist if crossings % 2 == 1 else -dist


def max_inscribed_circle(
    polygon: Polygon, precision: float | None = None, grid_n: int | None = None
) -> tuple[float, float, float]:
    """Largest circle fitting inside a single polygon (Polylabel).

    Uses Mapbox's "Polylabel" algorithm: a quadtree search that always
    expands the most promising cell (highest possible remaining distance,
    ``d + h*sqrt(2)`` for a cell of half-size ``h``), so nearly every
    distance query it makes narrows the search, unlike a fixed coarse
    grid (this function's previous implementation) followed by a
    general-purpose ``scipy.optimize.minimize`` polish, which spends most
    of its budget on grid cells nowhere near the true optimum and needs
    scipy only to correct for that. Distances are computed directly from
    precomputed edge-coordinate arrays (see :func:`_signed_dist_to_boundary`),
    not by allocating a Shapely ``Point``/calling ``.contains``/``.distance``
    per candidate, which is where most of the old implementation's time
    actually went for the small, simple polygons typical of building
    footprints.

    Args:
        polygon: A single Shapely Polygon.
        precision: Stop refining once no remaining cell can improve the
            best radius found by more than this (in the same units as the
            geometry, e.g. metres). Defaults to a fraction of the
            footprint's own size (tight enough for GNDT-scale metrics,
            reached in at most a few hundred distance evaluations).

            Looser precision was tried as a further speedup (~4.6x) but
            reverted: :func:`circle_tangent_points` matches tangent points
            against this circle within a *fixed* fraction of its radius,
            so a less-precisely-centred circle can miss real tangent
            points entirely, not just shift lengths by ~1%, but flip an
            asymmetric footprint (e.g. a T-shape) into the <=2-tangent-
            point "treat as a plain rectangle" fallback, silently
            discarding its real asymmetry. Confirmed by
            ``test_a_lengths_center_not_circle_center_when_asymmetric``
            failing at precision looser than ~0.2% for the T-shape test
            fixture.
        grid_n: Accepted for backward compatibility with the previous
            grid-search implementation; unused (Polylabel has no
            equivalent parameter, it adapts its own resolution).

    Returns:
        ``(cx, cy, r)``: centre and radius of the largest inscribed circle.
        ``r=0.0`` (centred on the centroid) for a degenerate (zero-area)
        polygon.
    """
    del grid_n  # kept for API compatibility only, see docstring

    minx, miny, maxx, maxy = polygon.bounds
    width, height = maxx - minx, maxy - miny
    if width <= 0 or height <= 0:
        c = polygon.centroid
        return float(c.x), float(c.y), 0.0

    if precision is None:
        # 0.1% of the footprint's own (smaller) extent: e.g. 2cm for a 20m
        # building -- see the "Looser precision" note above for why this
        # isn't looser.
        precision = min(width, height) * 1e-3

    edges = _polygon_ring_edges(polygon)

    cell_size = min(width, height)
    h = cell_size / 2.0

    # Seed the queue with a coarse grid of cells covering the whole bbox.
    heap: list[tuple[float, float, float, float, float]] = []
    x = minx
    while x < maxx:
        y = miny
        while y < maxy:
            cx, cy = x + h, y + h
            d = _signed_dist_to_boundary(cx, cy, edges)
            heapq.heappush(heap, (-(d + h * _SQRT2), cx, cy, h, d))
            y += cell_size
        x += cell_size

    # The bbox centre and centroid are good, cheap starting guesses -- a
    # thin/L-shaped footprint's true best cell can otherwise take a few
    # extra splits to reach.
    best_d, best_x, best_y = -math.inf, (minx + maxx) / 2, (miny + maxy) / 2
    for cand_x, cand_y in (
        ((minx + maxx) / 2, (miny + maxy) / 2),
        (polygon.centroid.x, polygon.centroid.y),
    ):
        d = _signed_dist_to_boundary(cand_x, cand_y, edges)
        if d > best_d:
            best_d, best_x, best_y = d, cand_x, cand_y

    while heap:
        neg_max, cx, cy, h, d = heapq.heappop(heap)
        if -neg_max - best_d <= precision:
            continue  # no remaining (or future child) cell can beat best by enough

        if d > best_d:
            best_d, best_x, best_y = d, cx, cy

        h2 = h / 2.0
        for ox, oy in ((-1, -1), (1, -1), (-1, 1), (1, 1)):
            ncx, ncy = cx + ox * h2, cy + oy * h2
            nd = _signed_dist_to_boundary(ncx, ncy, edges)
            heapq.heappush(heap, (-(nd + h2 * _SQRT2), ncx, ncy, h2, nd))

    return float(best_x), float(best_y), float(max(best_d, 0.0))


def circle_tangent_points(
    polygon: Polygon,
    cx: float,
    cy: float,
    r: float,
    n: int = 1440,
    tol_frac: float = 0.01,
) -> list[tuple[float, float]]:
    """Points where the inscribed circle touches the polygon boundary.

    Samples the circle at *n* angles, keeps samples within ``tol_frac * r``
    of the boundary, and collapses each contiguous run of close samples to
    one representative point (a true tangency is a single point; a flush
    contact along a straight edge segment collapses to its midpoint).

    Args:
        polygon: The Shapely Polygon the circle is inscribed in.
        cx, cy, r: Centre and radius of the inscribed circle.
        n: Number of angular samples.
        tol_frac: Distance-to-boundary tolerance, as a fraction of *r*.

    Returns:
        List of ``(x, y)`` tangent points.
    """
    if r < 1e-9:
        return []
    edges = _polygon_ring_edges(polygon)
    tol = max(r * tol_frac, 1e-9)

    # Vectorised over both the n angle samples *and* the (typically dozens
    # of) polygon edges at once, via one (n, n_edges) broadcast -- the
    # opposite access pattern from Polylabel's search (see
    # `_polygon_ring_edges`'s docstring): there, each candidate point is
    # tested one at a time against the edges, so NumPy's per-call overhead
    # dominates; here, all `n` samples are tested against all edges
    # together in a single call, so that overhead is paid once instead of
    # `n` times and the actual point-to-segment math dominates instead.
    edges_arr = np.asarray(edges, dtype=float)  # (E, 4): x1,y1,x2,y2
    x1, y1, x2, y2 = edges_arr[:, 0], edges_arr[:, 1], edges_arr[:, 2], edges_arr[:, 3]
    dx, dy = x2 - x1, y2 - y1
    len_sq = dx * dx + dy * dy
    len_sq_safe = np.where(len_sq > 0, len_sq, 1.0)

    thetas = np.linspace(0, 2 * np.pi, n, endpoint=False)
    px = cx + r * np.cos(thetas)
    py = cy + r * np.sin(thetas)

    t = ((px[:, None] - x1) * dx + (py[:, None] - y1) * dy) / len_sq_safe
    t = np.clip(t, 0.0, 1.0)
    proj_x = x1 + t * dx
    proj_y = y1 + t * dy
    dists = np.hypot(px[:, None] - proj_x, py[:, None] - proj_y).min(axis=1)
    pts = list(zip(px.tolist(), py.tolist()))
    close = dists < tol

    reps: list[tuple[float, float]] = []
    visited = np.zeros(len(close), dtype=bool)
    n_pts = len(close)
    for i in range(n_pts):
        if close[i] and not visited[i]:
            j, group = i, []
            while close[j % n_pts] and not visited[j % n_pts]:
                visited[j % n_pts] = True
                group.append(j % n_pts)
                j += 1
                if j % n_pts == i:
                    break
            reps.append(pts[group[len(group) // 2]])
    return reps


def main_element_a_lengths(
    polygon: Polygon,
    dir1: np.ndarray,
    dir2: np.ndarray,
    grid_n: int = 15,
) -> tuple[float, float, tuple[float, float]]:
    """GNDT 'a' lengths for both (L, a) configurations of a single footprint.

    Implements the paper's 3-step process (fig. 7): (1) inscribe the
    largest possible circle; (2) find its tangent points with the footprint
    boundary; (3) measure the extent of those tangent points along the
    footprint's own principal axes, this is the circumscribed rectangle
    "with sides parallel to the directions of the minimum bounding box of
    the footprint" the paper describes.

    A plain rectangle's inscribed circle only touches 2 opposite sides
    (collinear tangent points, degenerate along the other axis), so with
    <=2 tangent points both configurations collapse to the circle diameter
    directly rather than projecting (a numerically safer choice than
    projecting near-collinear points, which (especially for the inertia
    method, whose axes are not always exactly axis-aligned) can pick up a
    small spurious nonzero extent instead of a clean zero).

    Args:
        polygon: A single Shapely Polygon.
        dir1: Unit vector for the L1 axis.
        dir2: Unit vector for the L2 axis.
        grid_n: Grid resolution passed to :func:`max_inscribed_circle`.

    Returns:
        ``(a1, a2, center)``: a1 pairs with L1 (measured along dir2,
        perpendicular to dir1); a2 pairs with L2 (measured along dir1);
        ``center`` is the world-coordinate centre of the (a1 x a2)
        rectangle, the midpoint of the tangent points' projected bounds,
        which is generally NOT the inscribed circle's own centre (that's
        only true when the tangent points happen to be symmetric about it,
        e.g. for a plain rectangle).
    """
    cx, cy, r = max_inscribed_circle(polygon, grid_n=grid_n)
    touch_pts = circle_tangent_points(polygon, cx, cy, r)
    if len(touch_pts) <= 2:
        return 2 * r, 2 * r, (cx, cy)
    # Project relative to the circle centre, not raw (UTM-scale, ~1e5-1e6)
    # world coordinates: dir1/dir2 are only orthogonal to ~1e-5 in practice
    # (e.g. min_bounding_box's two directions come from independently
    # normalising two consecutive minimum_rotated_rectangle edges, not a
    # single rotation angle, so they're never exactly perpendicular), and
    # reconstructing a point as proj1*dir1 + proj2*dir2 amplifies that
    # tiny non-orthogonality by however large proj1/proj2 are. Projected
    # from the origin, proj1/proj2 are themselves ~1e5-1e6 (dominated by
    # the polygon's absolute position, not its few-metre size), turning a
    # 1e-5 basis error into a many-metre error in `center` -- confirmed on
    # real pilot-region data placing `center` 20+ m from the footprint.
    # Projected from the circle centre instead, proj1/proj2 are only ever
    # a few metres (the footprint's own size), so the same 1e-5 error
    # stays microscopic. a1/a2 (pure differences, no basis recombination)
    # were never affected either way.
    P = np.array(touch_pts) - (cx, cy)
    proj1 = P @ dir1
    proj2 = P @ dir2
    a2 = float(proj1.max() - proj1.min())
    a1 = float(proj2.max() - proj2.min())
    mid1 = (proj1.max() + proj1.min()) / 2
    mid2 = (proj2.max() + proj2.min()) / 2
    center = (
        cx + mid1 * dir1[0] + mid2 * dir2[0],
        cy + mid1 * dir1[1] + mid2 * dir2[1],
    )
    return a1, a2, center


def main_element_a_lengths_batch(
    gdf: gpd.GeoDataFrame,
    dir1: np.ndarray,
    dir2: np.ndarray,
    grid_n: int = 15,
) -> tuple[list[float], list[float], list[tuple[float, float]]]:
    """Batched :func:`main_element_a_lengths` over a GeoDataFrame.

    Args:
        gdf: GeoDataFrame of building footprints (projected CRS).
        dir1: (N, 2) unit vectors for the L1 axis.
        dir2: (N, 2) unit vectors for the L2 axis.
        grid_n: Grid resolution passed to :func:`max_inscribed_circle`.

    Returns:
        ``(a1_list, a2_list, center_list)``.
    """
    validate_geodataframe(gdf, context="main_element_a_lengths_batch")
    a1_list, a2_list, center_list = [], [], []
    filled = fill_holes(gdf.geometry)
    for i, poly in enumerate(filled):
        a1, a2, center = main_element_a_lengths(poly, dir1[i], dir2[i], grid_n=grid_n)
        a1_list.append(a1)
        a2_list.append(a2)
        center_list.append(center)
    return a1_list, a2_list, center_list


def setback_pieces(
    polygon: Polygon,
    dir1: np.ndarray,
    dir2: np.ndarray,
    min_area_fraction: float = 0.001,
) -> list[tuple[float, float, object]]:
    """All disconnected setback pieces of a single footprint.

    A setback is a connected component of ``hull.difference(footprint)``
    (paper fig. 8a). Each piece's own circumscribed-rectangle extents along
    *dir1* and *dir2* are computed, these are the GNDT-style "sides of the
    circumscribed rectangle" (fig. 8b) for that individual piece.

    This is the per-piece building block: :func:`setback_gndt_metrics` uses
    it internally (per building, vectorised) to pick the dominant
    configuration for beta2/beta6; this function exposes every piece, e.g.
    for visualising all of a T- or X-shape's setbacks individually.

    Args:
        polygon: A single Shapely Polygon.
        dir1: Unit vector for the L1 axis.
        dir2: Unit vector for the L2 axis.
        min_area_fraction: Minimum fractional area (of the convex hull) for
            a piece to be considered.

    Returns:
        List of ``(ext1, ext2, piece)`` tuples, sorted by piece area
        descending: ``ext1``/``ext2`` are the piece's own extents along
        *dir1*/*dir2*, and ``piece`` is its Shapely (Multi)Polygon geometry.
        Empty list for a convex footprint.
    """
    filled = Polygon(polygon.exterior)
    hull = filled.convex_hull
    if hull.area < 1e-12:
        return []
    gap = hull.difference(filled)
    parts = (
        list(gap.geoms)
        if hasattr(gap, "geoms")
        else ([gap] if not gap.is_empty else [])
    )

    results = []
    for part in parts:
        if part.area < hull.area * min_area_fraction:
            continue
        coords = shapely.get_coordinates(part)
        proj1 = coords @ dir1
        proj2 = coords @ dir2
        ext1 = float(proj1.max() - proj1.min())
        ext2 = float(proj2.max() - proj2.min())
        results.append((ext1, ext2, part))
    results.sort(key=lambda t: -t[2].area)
    return results


# ─────────────────────────────────────────────────────────────────────────────
# NTC-23 hole ratio — hole's own minimum bounding box
# ─────────────────────────────────────────────────────────────────────────────


def hole_h_over_l(
    gdf: gpd.GeoDataFrame, min_area_fraction: float = 0.001
) -> list[float]:
    """NTC-23 hole ratio ``h / L`` per footprint (worst hole).

    Per the paper: for each hole, a bounding rectangle is drawn aligned with
    the hole's OWN minimum bounding box (independent of, and generally not
    parallel to, the building's own principal axes); ``h`` is the shorter
    side of that box. ``L`` is the length of the building's cross-section
    through the hole's centroid, measured along the hole's longer axis.
    This is a distinct construction from ASCE7's area-based hole_ratio
    (``A_hole / A_filled``), the two must not be confused.

    Args:
        gdf: GeoDataFrame of building footprints (projected CRS).
        min_area_fraction: Minimum hole area (relative to the filled
            footprint) to be considered.

    Returns:
        List of h/L ratios (0.0 for footprints with no significant holes).
    """
    validate_geodataframe(gdf, context="hole_h_over_l")
    ratios = []
    for poly in gdf.geometry:
        filled = Polygon(poly.exterior)
        filled_area = filled.area
        best_ratio = 0.0
        for ring in poly.interiors:
            hole_poly = Polygon(ring)
            if filled_area < 1e-12 or hole_poly.area < filled_area * min_area_fraction:
                continue
            hole_gs = gpd.GeoSeries([hole_poly], crs=gdf.crs)
            L1h, dir1h, L2h, _ = min_bounding_box(hole_gs)
            h = L2h[0]
            long_dir = dir1h[0]

            cx, cy = hole_poly.centroid.coords[0]
            diag = np.hypot(
                filled.bounds[2] - filled.bounds[0], filled.bounds[3] - filled.bounds[1]
            )
            line = LineString(
                [
                    (cx - long_dir[0] * (diag + 1), cy - long_dir[1] * (diag + 1)),
                    (cx + long_dir[0] * (diag + 1), cy + long_dir[1] * (diag + 1)),
                ]
            )
            intersec = filled.intersection(line)
            parts = list(intersec.geoms) if hasattr(intersec, "geoms") else [intersec]
            pt_c = Point(cx, cy)
            closest = min(parts, key=lambda g: g.centroid.distance(pt_c), default=None)
            L = closest.length if closest is not None else 0.0

            ratio = h / (L + 1e-12) if L > 1e-12 else 0.0
            best_ratio = max(best_ratio, ratio)
        ratios.append(best_ratio)
    return ratios


# ─────────────────────────────────────────────────────────────────────────────
# Contact-edge helpers (used by position module)
# ─────────────────────────────────────────────────────────────────────────────


def split_linestring_to_segments(ls: shapely.LineString) -> shapely.MultiLineString:
    """Split any linear geometry into individual two-point segments.

    Accepts LineString, LinearRing, or MultiLineString.  Each output segment
    has exactly 2 coordinate pairs so that :func:`edge_normal` can always
    compute a well-defined normal.

    Args:
        ls: A Shapely linear geometry.

    Returns:
        MultiLineString whose parts are all two-point LineStrings.
    """
    segs = []
    geom_type = shapely.get_type_id(ls)
    # MultiLineString (type id 5) → recurse on parts
    if geom_type == 5:
        for part in shapely.get_parts(ls):
            segs.extend(_two_point_segments(part))
    else:
        segs.extend(_two_point_segments(ls))
    if not segs:
        return shapely.MultiLineString()
    return shapely.MultiLineString(segs)


def _two_point_segments(ls: shapely.LineString) -> list[shapely.LineString]:
    """Return a list of two-point (coord[i], coord[i+1]) LineStrings."""
    coords = shapely.get_coordinates(ls)
    return [
        LineString([coords[i], coords[i + 1]])
        for i in range(len(coords) - 1)
        if np.linalg.norm(coords[i] - coords[i + 1]) > 1e-9  # skip zero-length
    ]


def select_touching_edges(gdf: gpd.GeoDataFrame, buffer: float = 0) -> gpd.GeoDataFrame:
    """Keep only boundary segments of each footprint that touch neighbours.

    Args:
        gdf: GeoDataFrame of building footprints (projected CRS).
        buffer: Contact detection buffer (metres).

    Returns:
        Copy of *gdf* with geometry replaced by touching boundary segments.
    """
    out = gdf.copy()
    buf = max(buffer, 0.0001)
    union = shapely.buffer(
        out.geometry.union_all(), buf, cap_style="square", join_style="mitre"
    )
    union = shapely.buffer(
        union, -buffer - 0.001, cap_style="square", join_style="mitre"
    )
    # NOTE on performance: the per-row `.boundary.intersection(union)` below
    # looks like it should be O(N^2) (N intersections against one city-sized
    # union), and an STRtree variant that unions only each row's local
    # neighbourhood was benchmarked as a replacement. It is *not* faster:
    # GEOS' overlay already builds its own edge index over `union`, so this
    # vectorised form measures as linear in N (64 -> 25 600 unit squares:
    # 0.002 s -> 0.64 s), while the per-row STRtree loop was ~5x slower at
    # every size (0.011 s -> 4.30 s) because of the Python-level loop and N
    # separate union/buffer calls. Do not "optimise" this into a per-row loop.
    # `prepare()` is kept because it is free, though it mainly accelerates
    # predicates rather than overlay results.
    if not union.is_valid:  # mitre-joined buffers of a city-sized union can self-touch
        union = shapely.make_valid(union)
    shapely.prepare(union)
    boundaries = (
        out.geometry.buffer(max(buffer, 0.001), cap_style="square", join_style="mitre")
        .buffer(min(-buffer, -0.001), cap_style="square", join_style="mitre")
        .boundary
    )
    try:
        out.geometry = boundaries.intersection(union)
    except shapely.errors.GEOSException:
        # Floating-point overlay can still fail ("side location conflict") on
        # nearly coincident edges; snap-rounding overlay on a 1 micrometre grid
        # is robust and only used when needed, so other results are unchanged.
        out.geometry = shapely.intersection(
            boundaries.to_numpy(), union, grid_size=1e-6
        )
    return out


def explode_edges(gdf: gpd.GeoDataFrame, min_length: float = 0.0) -> gpd.GeoDataFrame:
    """Explode boundary geometries into individual two-point segments.

    Args:
        gdf: GeoDataFrame with LineString/MultiLineString geometry.
        min_length: Minimum segment length to retain (metres).

    Returns:
        Exploded GeoDataFrame with an ``edges`` geometry column. The
        original (pre-split) geometry column is dropped: leaving it in
        place is a footgun for any later ``.apply(..., axis=1)`` call,
        since a plain row ``Series`` resolves ``r.geometry`` by column
        label, not by the GeoDataFrame's active-geometry column, it
        would silently return the stale, un-split geometry instead of the
        two-point ``edges`` segment.
    """
    out = gdf.copy()
    crs = gdf.crs
    geom_col = out.geometry.name
    out = out[~out.geometry.is_empty].explode(index_parts=False).reset_index(drop=True)
    out["edges"] = out.geometry.apply(split_linestring_to_segments)
    out = (
        out.drop(columns=geom_col)
        .set_geometry("edges", crs=crs)
        .explode()
        .reset_index(drop=True)
    )
    out = out[out["edges"].length > max(min_length, 0.001)]
    return out


def centre_of_mass_and_stiffness(
    geoms: gpd.GeoSeries | gpd.GeoDataFrame,
    wall_height: float = 3.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Centre of mass (CM) and centre of stiffness (CS) under the hollow-box
    building assumption (uniform walls + a slab, see paper eq. 1).

    The building is modelled as a hollow box: a horizontal slab (ceiling),
    whose mass is distributed like the footprint polygon's own area, plus
    perimeter walls of height *wall_height*, whose mass is distributed along
    the polygon boundary (exterior + interior/hole rings). CM is the
    area/perimeter-weighted average of the two centroids; CS, the centre of
    the lateral-force-resisting elements (the walls), is the boundary
    centroid alone.

    Args:
        geoms: GeoSeries or GeoDataFrame of Polygon geometries (projected CRS).
        wall_height: Assumed storey height (m). Cancels out of the CM formula
            for additional identical storeys, but is kept as a parameter
            since it is the physical weight of the wall mass relative to the
            slab mass for a single storey.

    Returns:
        ``(cm, cs)`` each an (N, 2) array of (x, y) coordinates.
    """
    validate_geodataframe(geoms, context="centre_of_mass_and_stiffness")
    if isinstance(geoms, gpd.GeoDataFrame):
        geoms = geoms.geometry

    area = geoms.area.values
    boundary = geoms.boundary
    perimeter = boundary.length.values

    slab_centroid = np.column_stack([geoms.centroid.x.values, geoms.centroid.y.values])
    wall_centroid = np.column_stack(
        [boundary.centroid.x.values, boundary.centroid.y.values]
    )

    wall_weight = perimeter * wall_height
    total_weight = area + wall_weight
    # Degenerate (zero-area / zero-perimeter) geometries fall back to the slab centroid.
    safe_total = np.where(total_weight > 1e-12, total_weight, 1.0)

    cm = (
        slab_centroid * area[:, None] + wall_centroid * wall_weight[:, None]
    ) / safe_total[:, None]
    cs = wall_centroid

    return cm, cs


def floor_radius_of_gyration(
    geoms: gpd.GeoSeries | gpd.GeoDataFrame,
    cm: np.ndarray,
    cs: np.ndarray,
    wall_height: float = 3.0,
) -> np.ndarray:
    """Radius of gyration ``l_s`` of the floor mass about the centre of mass (EC8).

    Hollow-box mass model, the same used by :func:`centre_of_mass_and_stiffness`: a slab and
    perimeter walls of ``wall_height`` metres, both of the same thickness and density, so the
    mass per unit thickness is ``area`` for the slab and ``length * wall_height`` for the walls.
    The polar moments are taken about the centre of mass ``cm`` (parallel-axis theorem)::

        I   = (I1 + I2) + A |c_slab - cm|^2  +  H * (I_line + P |c_wall - cm|^2)
        M   = A + H * P
        l_s = sqrt(I / M)

    where ``I_line`` is the polar moment of the boundary line (exterior ring and courtyards)
    about its own centroid. With ``wall_height = 0`` this is the slab-only value
    ``sqrt((I1 + I2) / A)``, ``sqrt((Lx^2 + Ly^2) / 12)`` for a rectangle.

    Args:
        geoms: GeoSeries or GeoDataFrame of Polygon geometries (projected CRS).
        cm: (N, 2) centres of mass (slab + walls).
        cs: (N, 2) boundary centroids, the centre of stiffness.
        wall_height: Assumed storey height (m).

    Returns:
        (N,) array of ``l_s`` in metres.
    """
    validate_geodataframe(geoms, context="floor_radius_of_gyration")
    if isinstance(geoms, gpd.GeoDataFrame):
        geoms = geoms.geometry
    area = geoms.area.values
    perimeter = geoms.boundary.length.values
    slab_c = np.column_stack([geoms.centroid.x.values, geoms.centroid.y.values])
    i1, _, i2, _ = calc_principal_inertia(geoms)
    i_line = np.zeros(len(geoms))
    for i, poly in enumerate(geoms):
        for ring in shapely.get_rings(poly):
            xy = np.asarray(ring.coords, dtype=float)
            a, b = xy[:-1], xy[1:]
            length = np.hypot(*(b - a).T)
            mid = (a + b) / 2
            i_line[i] += np.sum(
                length * (((mid - cs[i]) ** 2).sum(axis=1) + length**2 / 12)
            )
    inertia = (i1 + i2) + area * ((slab_c - cm) ** 2).sum(axis=1)
    inertia += wall_height * (i_line + perimeter * ((cs - cm) ** 2).sum(axis=1))
    mass = area + wall_height * perimeter
    return np.sqrt(inertia / (mass + 1e-30))


def wall_stiffness(
    geoms: gpd.GeoSeries | gpd.GeoDataFrame,
    centre: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Lateral and torsional stiffness of the perimeter walls of each footprint.

    Hollow-box model: every boundary segment (exterior ring and courtyards) is a wall of
    identical thickness and height, so its in-plane stiffness is proportional to its length
    (``k = 1`` per metre of wall). A wall only resists forces along its own direction.

    For a segment of length ``l`` and direction ``t = (tx, ty)``, whose supporting line lies at
    perpendicular distance ``d`` from ``centre``:

    - translational stiffness tensor: ``l * [[tx*tx, tx*ty], [tx*ty, ty*ty]]``;
    - torsional stiffness about ``centre``: ``l * d**2``.

    The values are summed over all segments. They scale like ``length`` (translation) and
    ``length**3`` (torsion), so ``sqrt(K_theta / K)`` is a length, the torsional radius of EC8.

    Args:
        geoms: GeoSeries or GeoDataFrame of Polygon geometries (projected CRS).
        centre: (N, 2) array with the point torsion is measured about (the centre of stiffness).

    Returns:
        ``(Kxx, Kyy, Kxy, Ktheta)``, each an (N,) array. Units: m, m, m, m^3.
    """
    validate_geodataframe(geoms, context="wall_stiffness")
    if isinstance(geoms, gpd.GeoDataFrame):
        geoms = geoms.geometry
    n = len(geoms)
    kxx, kyy, kxy, kth = (np.zeros(n) for _ in range(4))
    for i, poly in enumerate(geoms):
        for ring in shapely.get_rings(poly):
            xy = np.asarray(ring.coords, dtype=float) - centre[i]
            a, d = xy[:-1], np.diff(xy, axis=0)
            length = np.hypot(d[:, 0], d[:, 1])
            ok = length > 1e-12
            a, d, length = a[ok], d[ok], length[ok]
            cross = (
                a[:, 0] * d[:, 1] - a[:, 1] * d[:, 0]
            )  # = length * perpendicular distance
            kxx[i] += np.sum(d[:, 0] ** 2 / length)
            kyy[i] += np.sum(d[:, 1] ** 2 / length)
            kxy[i] += np.sum(d[:, 0] * d[:, 1] / length)
            kth[i] += np.sum(cross**2 / length)
    return kxx, kyy, kxy, kth


def eq_circle_inertia(area: np.ndarray | float) -> np.ndarray:
    """Polar moment of inertia of a circle with the given area.

    For a circle of radius r (area = π r²), I_z = π r⁴ / 2 = area² / (2π).

    Args:
        area: Footprint area (m²).  Scalar or array.

    Returns:
        I_z of the equivalent circle (m⁴).
    """
    area = np.asarray(area, dtype=float)
    return area**2 / (2 * np.pi)


def explode_exterior_rings(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Explode each polygon into its exterior ring LineString only (no holes).

    Used by :func:`convex_hull_irregularity` to iterate over boundary edges
    while ignoring interior courtyards.

    Args:
        gdf: GeoDataFrame of Polygon geometries.

    Returns:
        GeoDataFrame with geometry replaced by the exterior LineString,
        one row per input polygon (no exploding of multi-parts).
    """
    out = gdf.copy()
    crs = gdf.crs
    out.geometry = out.geometry.apply(
        lambda g: LineString(g.exterior.coords) if hasattr(g, "exterior") else g
    )
    out.crs = crs
    return out


def explode_rings(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Explode each polygon into its exterior + interior ring LineStrings.

    Args:
        gdf: GeoDataFrame of Polygon geometries.

    Returns:
        GeoDataFrame with one row per ring.
    """
    out = gdf.copy()
    crs = gdf.crs
    out["_ext"] = out.exterior
    out["_int"] = out.interiors
    out.geometry = out.apply(
        lambda r: shapely.MultiLineString(list(r["_int"]) + [r["_ext"]]), axis=1
    )
    out.crs = crs
    return out.drop(columns=["_ext", "_int"]).explode().reset_index(drop=True)


def edge_normal(segment: LineString, scale: float = 1.0) -> tuple[Point, np.ndarray]:
    """Unit normal of a segment, optionally scaled by contact area.

    Args:
        segment: Shapely LineString.  Only the first and last coordinate are
            used, so multi-point LineStrings are handled correctly.
        scale: If > 0, scale the normal by ``scale × length`` (i.e., scale is
            the building height, giving force ∝ wall area).
            If 0, return a pure unit normal.

    Returns:
        ``(midpoint, force_vector)`` where ``force_vector`` has magnitude
        ``scale × length`` (or 1 when scale=0).
    """
    midpoint = segment.interpolate(0.5, normalized=True)
    coords = shapely.get_coordinates(segment)
    p1 = coords[0]
    # Use whichever vertex is farthest from p1 to define the tangent: for a
    # simple 2-point segment this is just coords[-1], but for a multi-point
    # segment whose first and last points happen to coincide (e.g. an
    # out-and-back or looped contact boundary in messy real-world data),
    # coords[-1] - p1 would be the zero vector even though the segment has
    # non-zero length, giving a NaN normal after normalisation.
    dists = np.linalg.norm(coords - p1, axis=1)
    far_idx = int(np.argmax(dists))
    if dists[far_idx] < 1e-12:
        # Genuinely a single point: no well-defined direction, no force.
        return midpoint, np.zeros(2)
    tangent = coords[far_idx] - p1
    normal = np.array([-tangent[1], tangent[0]])
    normal /= np.linalg.norm(normal)
    if scale == 0:
        return midpoint, normal
    return midpoint, normal * (scale * segment.length)


def edge_momentum(
    midpoint: Point,
    force: np.ndarray,
    centroid: Point,
    min_dist: float = 0.0,
) -> np.ndarray:
    """Moment of a contact force about the footprint centroid.

    Returns a 4-element array encoding whether the moment helps or hinders
    torsion.  Elements: [total, only_if_pos, only_if_neg_from_close, only_if_pos_from_close].

    Args:
        midpoint: Application point of the force.
        force: 2-D force vector.
        centroid: Reference point (footprint centroid).
        min_dist: If the edge is closer than this to the centroid, the
            momentum is only counted when it reduces the net torque.

    Returns:
        4-element NumPy float array.
    """
    r = np.array([midpoint.x - centroid.x, midpoint.y - centroid.y])
    M = float(r[0] * force[1] - r[1] * force[0])  # 2-D cross product = torque
    dist = float(np.linalg.norm(r))
    if dist < min_dist:
        if M > 0:
            return np.array([M, 0.0, M, 0.0])
        else:
            return np.array([M, 0.0, 0.0, M])
    return np.array([M, M, M, M])
