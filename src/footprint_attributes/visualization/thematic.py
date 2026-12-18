"""Thematic map data and topics for :func:`footprint_attributes.visualization.build_map`.

Everything here prepares what the fancymaps page needs: the attribute columns of a footprint layer
(shape indices, block position, plan sizes, bearings), the hidden ``_arr_*`` columns that hold the arrows
(plan dimensions, inertia axes, contact forces) and the :class:`fancymaps.Topic` presets that switch
attributes, view, arrows and popup together.

Arrows are drawn by the page at their true place and length. Each ``_arr_*`` value is a flat list
``[x1, y1, x2, y2, ...]`` of segments in integer decimetres east/north of the centre of the building's
bounding box (see ``fancymaps.pack_segments``).
"""

from __future__ import annotations

import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

#: Light gray of the buildings in topics that do not colour them.
NEUTRAL_GRAY = "#d9d9d9"

#: Shape columns each norm topic shows (the norm charts of fancymaps use the same column names).
NORM_COLUMNS = {
    "EC8": ["EC8_eccentricityRatio", "EC8_radiusRatio", "EC8_compactness"],
    "ASCE7": ["ASCE7_setbackRatio", "ASCE7_holeRatio", "ASCE7_parallelityAngle"],
    "GNDTII": [
        "GNDTII_beta1_mainShapeSlenderness",
        "GNDTII_beta2_setbackRatio",
        "GNDTII_beta4_eccentricityRatio",
        "GNDTII_beta6_setbackSlenderness",
    ],
    "NTC23": ["NTC23_setbackRatio", "NTC23_holeRatio", "NTC23_heightSlenderness"],
    "CSCR2010": ["CSCR2010_eccentricityRatio"],
}
NORM_LABELS = {
    "EC8": "EC8",
    "ASCE7": "ASCE 7",
    "GNDTII": "GNDT-II",
    "NTC23": "NTC 23",
    "CSCR2010": "CSCR 2010",
}
#: Columns that are not tied to one norm.
ECCENTRICITY_COLUMNS = [
    "EC8_eccentricityRatio",
    "GNDTII_beta4_eccentricityRatio",
    "CSCR2010_eccentricityRatio",
    "EC8_radiusRatio",
]
SLENDERNESS_COLUMNS = [
    "slendernessBbox",
    "slendernessInertia",
    "GNDTII_beta1_mainShapeSlenderness",
    "GNDTII_beta6_setbackSlenderness",
    "NTC23_heightSlenderness",
]
#: Columns requested from :func:`footprint_attributes.run`.
RUN_COLUMNS = [
    "EC8",
    "ASCE7",
    "GNDTII",
    "CSCR2010",
    "NTC23",
    "slenderness",
    "polsbyPopper",
    "convexHullIrregularity",
    "inertiaCircleRatio",
    "position",
]


# -- small geometry helpers ------------------------------------------------------------------------
def _largest_polygon(geom):
    """Largest Polygon of a (repaired) geometry, or the geometry itself if it is one polygon."""
    if geom.geom_type == "Polygon":
        return geom
    parts = [
        p
        for g in getattr(geom, "geoms", [geom])
        for p in (g.geoms if g.geom_type == "MultiPolygon" else [g])
        if p.geom_type == "Polygon"
    ]
    return max(parts, key=lambda p: p.area) if parts else geom


def _clean_utm(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Footprints in a metric CRS, repaired, one polygon each (as footprint_attributes needs)."""
    g = gdf[["geometry"]].copy()
    g = (
        g.to_crs(g.estimate_utm_crs())
        if g.crs is not None and g.crs.is_geographic
        else g
    )
    g["geometry"] = [
        _largest_polygon(x) for x in shapely.make_valid(g.geometry.to_numpy())
    ]
    return g


def _bearing(vec: np.ndarray) -> np.ndarray:
    """Compass bearing in degrees [0, 360) of ``(dx, dy)`` vectors (clockwise from north)."""
    return (np.degrees(np.arctan2(vec[:, 0], vec[:, 1])) % 360.0).round(2)


def _pack(seg: np.ndarray, centre: np.ndarray) -> list[list[int]]:
    """Pack ``(N, 4)`` segments (x1, y1, x2, y2 in metres) as integer decimetres relative to ``centre`` (N, 2)."""
    rel = (np.asarray(seg, float) - np.tile(centre, 2)) * 10.0
    return [
        [int(round(v)) for v in row] if np.all(np.isfinite(row)) else None
        for row in rel
    ]


def _centered(anchor, vec) -> np.ndarray:
    anchor, vec = np.asarray(anchor, float), np.asarray(vec, float)
    return np.hstack([anchor - vec / 2, anchor + vec / 2])


# -- size columns and arrow columns ----------------------------------------------------------------
def size_columns(gdf: gpd.GeoDataFrame) -> pd.DataFrame:
    """Plan dimensions of each building, measured on the minimum bounding box axes.

    Columns (metres, bearings in degrees clockwise from north): ``sizeL1`` (long side), ``sizeL2``,
    ``sizeA1`` / ``sizeA2`` (main rectangle along the two axes), ``sizeB`` / ``sizeC`` (dominant setback
    along and across its axis), ``sizeSetbackRatio``, ``sizeDir1``, ``sizeDir2``, ``sizeBDir``, ``sizeCDir``.

    Args:
        gdf: Footprints (any CRS).

    Returns:
        DataFrame indexed like ``gdf``.
    """
    from ..geometry import min_bounding_box
    from ..notebook_utils import basic_length_axis

    g = _clean_utm(gdf)
    L1, d1, L2, d2 = (np.asarray(v, float) for v in min_bounding_box(g))
    ax = basic_length_axis(g, L1, d1, L2, d2)
    b, b_dir = np.asarray(ax["b"], float), np.asarray(ax["b_dir"], float)
    side = np.where(
        np.abs((b_dir * d1).sum(axis=1)) > 0.5, L1, L2
    )  # side of the box that b is measured along
    out = pd.DataFrame(
        {
            "sizeL1": L1,
            "sizeL2": L2,
            "sizeA1": np.asarray(ax["a1"], float),
            "sizeA2": np.asarray(ax["a2"], float),
            "sizeB": b,
            "sizeC": np.asarray(ax["c"], float),
            "sizeSetbackRatio": b / np.maximum(side, 1e-9),
            "sizeDir1": _bearing(d1),
            "sizeDir2": _bearing(d2),
            "sizeBDir": _bearing(b_dir),
            "sizeCDir": _bearing(np.asarray(ax["c_dir"], float)),
        },
        index=gdf.index,
    )
    return out.round(3)


def inertia_columns(gdf: gpd.GeoDataFrame) -> pd.DataFrame:
    """Principal axes of inertia: ``inertiaL1`` / ``inertiaL2`` (metres) and ``inertiaBearing`` (degrees)."""
    from .. import direction

    g = _clean_utm(gdf)
    L1, d1, L2, _d2, bearing = direction.inertia(g, mode="all")
    return pd.DataFrame(
        {
            "inertiaL1": np.asarray(L1, float),
            "inertiaL2": np.asarray(L2, float),
            "inertiaBearing": np.asarray(bearing, float),
        },
        index=gdf.index,
    ).round(3)


def arrow_columns(
    gdf: gpd.GeoDataFrame,
    height_column: str | None = "height",
    max_contacts: int = 8,
    force_percentile: float = 80.0,
    force_max_side_factor: float = 3.0,
) -> pd.DataFrame:
    """Hidden ``_arr_*`` columns with the geometry of the arrows of the Building sizes, Direction and Block position topics.

    - ``_arr_L1`` / ``_arr_L2``: the two plan dimensions through the centroid along the box axes.
    - ``_arr_a1`` / ``_arr_a2``: the main rectangle of the footprint, at its own centre.
    - ``_arr_b`` / ``_arr_c``: the dominant setback, at the setback itself.
    - ``_arr_i1`` / ``_arr_i2``: the principal axes of inertia through the centroid.
    - ``_arr_forces``: one segment per touching wall and ``_arr_resultant``: the net force at the centroid.
      All forces use the same scale, set so that the ``force_percentile``-th percentile of force over the
      longer plan side is as long as that side. Longer arrows are not cut, only limited to
      ``force_max_side_factor`` times the longer side. At most ``max_contacts`` contacts per building.

    Args:
        gdf: Footprints.
        height_column: Column with heights in metres (weights the wall forces). Missing heights use the median,
            or 3 m when there is no height at all.
        max_contacts: Contact arrows kept per building.
        force_percentile: Percentile of force over plan side that sets the common arrow scale.
        force_max_side_factor: Longest arrow, in times the longer plan side of its building.

    Returns:
        DataFrame indexed like ``gdf`` with the ``_arr_*`` columns. The force scale is in ``attrs["force_scale"]``.
    """
    from .. import direction
    from ..geometry import min_bounding_box
    from ..notebook_utils import basic_length_axis
    from ..position import contact_force_vectors

    g = _clean_utm(gdf).reset_index(drop=True)
    n = len(g)
    bounds = g.geometry.bounds.to_numpy()
    centre = np.column_stack(
        [(bounds[:, 0] + bounds[:, 2]) / 2, (bounds[:, 1] + bounds[:, 3]) / 2]
    )
    L1, d1, L2, d2 = (np.asarray(v, float) for v in min_bounding_box(g))
    ax = basic_length_axis(g, L1, d1, L2, d2)
    iL1, idir1, iL2, idir2, _ = direction.inertia(g, mode="all")
    iL1, iL2, idir1, idir2 = (np.asarray(v, float) for v in (iL1, iL2, idir1, idir2))
    centroids = np.column_stack([g.geometry.centroid.x, g.geometry.centroid.y])

    def start_vec(key):
        s, v = (
            np.asarray(ax[f"{key}_start"], float),
            np.asarray(ax[f"{key}_vector"], float),
        )
        return np.hstack([s, s + v])

    segs = {
        "L1": _centered(ax["centroids"], d1 * L1[:, None]),
        "L2": _centered(ax["centroids"], d2 * L2[:, None]),
        "a1": _centered(ax["a_centers"], d2 * np.asarray(ax["a1"], float)[:, None]),
        "a2": _centered(ax["a_centers"], d1 * np.asarray(ax["a2"], float)[:, None]),
        "b": start_vec("b"),
        "c": start_vec("c"),
        "i1": _centered(centroids, idir1 * iL1[:, None]),
        "i2": _centered(centroids, idir2 * iL2[:, None]),
    }
    out = pd.DataFrame(
        {f"_arr_{k}": _pack(v, centre) for k, v in segs.items()}, index=range(n)
    )

    h = (
        pd.to_numeric(gdf[height_column], errors="coerce").to_numpy()
        if height_column in gdf
        else np.full(n, np.nan)
    )
    g["_h"] = np.where(np.isnan(h), np.nanmedian(h) if np.isfinite(h).any() else 3.0, h)
    out["_arr_forces"], out["_arr_resultant"] = None, None
    out.attrs["force_scale"] = 0.0
    try:
        edges, res = contact_force_vectors(g, height_column="_h")
    except Exception as exc:  # contacts are optional: the rest of the arrows still work
        warnings.warn(f"contact forces skipped: {exc}", stacklevel=2)
        edges, res = [], []
    if len(edges):
        side = np.maximum(L1, L2)
        ev = np.vstack(edges["vector"].to_numpy()).astype(float)
        rv = np.vstack(res["vector"].to_numpy()).astype(float)
        ratio = np.concatenate(
            [
                np.hypot(*ev.T) / side[edges["geom_id"].to_numpy()],
                np.hypot(*rv.T) / side[res["geom_id"].to_numpy()],
            ]
        )
        top = float(np.percentile(ratio, force_percentile))
        scale = 1.0 / top if top > 0 else 0.0  # the same for all buildings
        out.attrs["force_scale"] = float(scale)
        ea, ids = (
            np.vstack(edges["anchor"].to_numpy()).astype(float),
            edges["geom_id"].to_numpy(),
        )

        def limited(
            vec, which
        ):  # same scale for all, only absurdly long arrows are shortened
            v = vec * scale
            length = np.maximum(np.hypot(*v.T), 1e-12)
            return (
                v
                * np.minimum(1.0, force_max_side_factor * side[which] / length)[:, None]
            )

        ev_c, rv_c = limited(ev, ids), limited(rv, res["geom_id"].to_numpy())
        mag = np.hypot(*ev.T)
        for i in np.unique(ids):
            k = np.where(ids == i)[0]
            k = k[np.argsort(-mag[k])][:max_contacts]
            seg = np.hstack([ea[k], ea[k] + ev_c[k]])
            out.at[int(i), "_arr_forces"] = [
                v for row in _pack(seg, np.tile(centre[i], (len(k), 1))) for v in row
            ]
        ra, rids = (
            np.vstack(res["anchor"].to_numpy()).astype(float),
            res["geom_id"].to_numpy(),
        )
        for j, i in enumerate(rids):
            seg = np.hstack([ra[j], ra[j] + rv_c[j]])[None, :]
            out.at[int(i), "_arr_resultant"] = _pack(seg, centre[int(i)][None, :])[0]
    out.index = gdf.index
    return out


# -- the data of a map -------------------------------------------------------------------------------
def shape_index(result: pd.DataFrame) -> np.ndarray:
    """The 4-category shape index: regular, eccentricity (EC8 e/r > 0.3), shape (ASCE 7 setback > 0.20) or
    slenderness (plan slenderness > 4). Slenderness wins over shape, shape over eccentricity."""
    key = np.full(len(result), "regular", dtype=object)
    if "EC8_eccentricityRatio" in result:
        key[result["EC8_eccentricityRatio"] > 0.3] = "eccentricity"
    if "ASCE7_setbackRatio" in result:
        key[result["ASCE7_setbackRatio"] > 0.20] = "shape"
    if "slendernessInertia" in result:
        key[result["slendernessInertia"] > 4.0] = "slenderness"
    return key


def map_columns(
    gdf: gpd.GeoDataFrame, height_column: str | None = "height", arrows: bool = True
) -> gpd.GeoDataFrame:
    """Everything a map can show for ``gdf``: shape indices, position, sizes, bearings and the arrow columns.

    Columns that ``gdf`` already has are kept as they are. The result is in EPSG:4326 with a string ``id``.

    Args:
        gdf: Footprints (any CRS) with an optional height column.
        height_column: Column with heights in metres, or None. Without heights the buildings are drawn flat,
            the position step uses a 3 m wall and ``NTC23_heightSlenderness`` is left out.
        arrows: Also compute the hidden ``_arr_*`` arrow columns (a few seconds per thousand buildings).

    Returns:
        GeoDataFrame in EPSG:4326.
    """
    import footprint_attributes

    base = gdf.copy()
    if "id" not in base.columns:
        base["id"] = base.index.astype(str)
    base["id"] = base["id"].astype(str)
    has_height = (
        bool(height_column)
        and height_column in base.columns
        and base[height_column].notna().any()
    )
    work = base[["id", "geometry"]].copy()
    if base.crs is not None and base.crs.is_geographic:
        work = work.to_crs(work.estimate_utm_crs())
    work["geometry"] = [
        _largest_polygon(x) for x in shapely.make_valid(work.geometry.to_numpy())
    ]
    cfg: dict = {"columns": list(RUN_COLUMNS)}
    if has_height:
        h = pd.to_numeric(base[height_column], errors="coerce")
        work["height"] = h.fillna(
            h.median()
        ).to_numpy()  # position and height slenderness need a height everywhere
        cfg["position"] = {"height_column": "height"}
    else:
        cfg["columns"] = [c for c in cfg["columns"] if c != "NTC23"] + [
            c for c in NORM_COLUMNS["NTC23"] if "Height" not in c
        ]
    res = footprint_attributes.run(work, config=cfg)
    new = pd.DataFrame(res.drop(columns=["geometry", "id", "height"], errors="ignore"))
    new.index = base.index
    out = pd.concat(
        [base, new.drop(columns=[c for c in new if c in base.columns])], axis=1
    )
    for part in (size_columns(base), inertia_columns(base)):
        out = pd.concat(
            [out, part.drop(columns=[c for c in part if c in out.columns])], axis=1
        )
    out["shapeIndex"] = shape_index(out)
    if arrows:
        arr = arrow_columns(base, height_column if has_height else None)
        out = pd.concat(
            [out, arr.drop(columns=[c for c in arr if c in out.columns])], axis=1
        )
    out = gpd.GeoDataFrame(out, geometry=base.geometry.name, crs=base.crs)
    return out.to_crs(4326) if out.crs is not None else out


# -- topics ----------------------------------------------------------------------------------------
def _has(cols: set[str], *names: str) -> list[str]:
    return [n for n in names if n in cols]


def thematic_topics(gdf: gpd.GeoDataFrame) -> list:
    """The :class:`fancymaps.Topic` presets for the columns present in ``gdf``.

    Topics: Block position (2D, contact-force arrows), Building sizes (2D, light gray buildings, L1/L2
    arrows and a/b/c dimension lines), Direction (2D, bounding-box and inertia axes), one Shape topic per norm
    (EC8, GNDT-II, ASCE 7, NTC 23, CSCR 2010), Eccentricity and Slenderness (plan and height). A topic is left
    out when its columns are missing. The shape topics are 3D when the buildings have a height.

    Args:
        gdf: Output of :func:`map_columns`.

    Returns:
        List of ``fancymaps.Topic``.
    """
    from fancymaps import Arrow, Topic

    cols = set(gdf.columns)
    flat = "3d" if "height" in cols and gdf["height"].notna().any() else "2d"
    topics = []

    if "blockPosition" in cols:
        arrows = []
        if "_arr_forces" in cols:
            arrows = [
                Arrow(
                    segments="_arr_forces",
                    label="Contact forces",
                    style="arrow",
                    width=1.5,
                    gray=0.55,
                    visible=False,
                ),
                Arrow(
                    segments="_arr_resultant",
                    label="Resultant force",
                    style="arrow",
                    width=3.4,
                    gray=0.0,
                ),
            ]
        attrs = _has(
            cols,
            "blockPosition",
            "contactForce",
            "contactConfinementRatio",
            "contactAngularAcc",
            "contactAngle",
        )
        topics.append(
            Topic(
                "Block position",
                "blockPosition",
                attrs,
                "2d",
                [],
                arrows=arrows,
                popup=attrs,
                default_rasters=[],
                description="Position in the block and wall-contact forces "
                "(arrow length is proportional to the force).",
            )
        )

    if "sizeL1" in cols:
        arrows = []
        if "_arr_L1" in cols:
            arrows = [
                Arrow(
                    segments="_arr_L1",
                    label="L1 (long side)",
                    style="arrow",
                    bidirectional=True,
                    width=3.0,
                ),
                Arrow(
                    segments="_arr_L2",
                    label="L2 (short side)",
                    style="arrow",
                    bidirectional=True,
                    width=3.0,
                ),
                Arrow(
                    segments="_arr_a1",
                    label="a1 (main shape)",
                    style="dimension",
                    width=1.4,
                ),
                Arrow(
                    segments="_arr_a2",
                    label="a2 (main shape, other axis)",
                    style="dimension",
                    width=1.4,
                ),
                Arrow(
                    segments="_arr_b",
                    label="b (setback)",
                    style="dimension",
                    width=1.4,
                    dash=(0.4, 2.2),
                ),
                Arrow(
                    segments="_arr_c",
                    label="c (setback depth)",
                    style="dimension",
                    width=1.4,
                    dash=(0.4, 2.2),
                ),
            ]
        sz = [c for c in gdf.columns if c.startswith("size")]
        topics.append(
            Topic(
                "Building sizes",
                "sizeL1",
                [c for c in sz if "Dir" not in c],
                "2d",
                [],
                arrows=arrows,
                fixed_color=NEUTRAL_GRAY,
                popup=sz,
                default_rasters=[],
                description="Plan dimensions L1, L2, a1, a2 and the setback b, c at their true place.",
            )
        )

    if "inertiaBearing" in cols:
        arrows = []
        if "_arr_i1" in cols:
            arrows = [
                Arrow(
                    segments="_arr_L1",
                    label="L1 (bounding box)",
                    style="arrow",
                    bidirectional=True,
                    width=3.0,
                ),
                Arrow(
                    segments="_arr_L2",
                    label="L2 (bounding box)",
                    style="arrow",
                    bidirectional=True,
                    width=3.0,
                ),
                Arrow(
                    segments="_arr_i1",
                    label="Inertia axis 1",
                    style="arrow",
                    bidirectional=True,
                    width=1.6,
                    dash=(2.0, 2.0),
                    gray=0.45,
                ),
                Arrow(
                    segments="_arr_i2",
                    label="Inertia axis 2",
                    style="arrow",
                    bidirectional=True,
                    width=1.6,
                    dash=(2.0, 2.0),
                    gray=0.45,
                ),
            ]
        attrs = _has(cols, "sizeDir1", "inertiaBearing", "sizeL1", "inertiaL1")
        topics.append(
            Topic(
                "Direction",
                attrs[0],
                attrs,
                "2d",
                [],
                arrows=arrows,
                popup=attrs,
                default_rasters=[],
                fixed_color=NEUTRAL_GRAY,
                description="Building axes from the bounding box (solid) "
                "and from the principal moments of inertia (dashed).",
            )
        )

    comp = [c for c in gdf.columns if c.startswith("compliance_")]
    for norm, names in NORM_COLUMNS.items():
        attrs = _has(cols, *names)
        if attrs:
            pop = attrs + [c for c in comp if c.split("_")[1] == norm]
            topics.append(
                Topic(
                    NORM_LABELS[norm],
                    attrs[0],
                    attrs,
                    flat,
                    [],
                    popup=pop,
                    default_rasters=[],
                    description=f"{NORM_LABELS[norm]} shape parameters, with the norm limit and "
                    "compliance of each.",
                )
            )
    ecc = _has(cols, *ECCENTRICITY_COLUMNS)
    if len(ecc) > 1:
        topics.append(
            Topic(
                "Eccentricity",
                ecc[0],
                ecc,
                flat,
                [],
                popup=ecc,
                default_rasters=[],
                description="Eccentricity and torsional radius across norms.",
            )
        )
    slender = _has(cols, *SLENDERNESS_COLUMNS)
    if slender:
        topics.append(
            Topic(
                "Slenderness",
                slender[0],
                slender,
                flat,
                [],
                popup=slender,
                default_rasters=[],
                description="Plan slenderness (EC8, GNDT-II) and height slenderness (NTC 23).",
            )
        )
    return topics
