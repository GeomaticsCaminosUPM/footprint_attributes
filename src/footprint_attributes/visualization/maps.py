"""Interactive thematic map of footprint attributes (fancymaps).

:func:`build_map` computes the shape indices, block position, plan sizes and arrows of one or more footprint
layers (:mod:`.thematic`) and shows them in a single self-contained fancymaps page: one Topic per concept
(Block position, Building sizes, Direction, one Shape topic per norm, Eccentricity, Slenderness), norm charts
with the limit of each parameter in the Plots tab, a separate building popup and satellite or Esri basemaps.
Needs the ``visualization`` extra (``pip install "footprint-attributes[visualization]"``).

The constants below (norm table, position colours, shape-index categories) are also used by the docs figures.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import numpy as np

from . import style as _style

#: The 15 raw, physical-unit shape/plan-irregularity metrics shown by the
#: map, plus each one's code limit/direction/unit -- mirrors
#: footprint_attributes/config.py's own limits (kept separate since the
#: map's coloring needs a flat, JS-friendly table, not config.py's
#: multi-limit-list structure used for compliance scoring).
_NORM_SPECS = [
    (
        "EC8_eccentricityRatio",
        "EC8 eccentricity ratio",
        0.30,
        True,
        "",
        "EC8: eccentricity <= 0.30",
        "EC8",
    ),
    (
        "EC8_radiusRatio",
        "EC8 radius ratio",
        1.0,
        False,
        "",
        "EC8: radius ratio r_t / l_s >= 1.00",
        "EC8",
    ),
    (
        "EC8_compactness",
        "EC8 compactness",
        0.95,
        False,
        "",
        "EC8: compactness >= 0.95",
        "EC8",
    ),
    (
        "ASCE7_setbackRatio",
        "ASCE 7 setback ratio",
        0.20,
        True,
        "",
        "ASCE 7: setback ratio <= 0.20",
        "ASCE7",
    ),
    (
        "ASCE7_holeRatio",
        "ASCE 7 hole ratio",
        0.25,
        True,
        "",
        "ASCE 7: hole ratio <= 0.25",
        "ASCE7",
    ),
    (
        "ASCE7_parallelityAngle",
        "ASCE 7 parallelity angle",
        10,
        True,
        "°",
        "ASCE 7: angle <= 10° (triangular fails)",
        "ASCE7",
    ),
    (
        "GNDTII_beta1_mainShapeSlenderness",
        "GNDT-II β1 (slenderness)",
        0.4,
        False,
        "",
        "GNDT-II β1 >= 0.4 (grade D fails)",
        "GNDTII",
    ),
    (
        "GNDTII_beta2_setbackRatio",
        "GNDT-II β2 (setback ratio)",
        0.3,
        True,
        "",
        "GNDT-II β2 <= 0.3 (grade D fails)",
        "GNDTII",
    ),
    (
        "GNDTII_beta4_eccentricityRatio",
        "GNDT-II β4 (eccentricity ratio)",
        0.4,
        True,
        "",
        "GNDT-II β4 <= 0.4 (grade C fails)",
        "GNDTII",
    ),
    (
        "GNDTII_beta6_setbackSlenderness",
        "GNDT-II β6 (setback slenderness)",
        0.25,
        False,
        "",
        "GNDT-II β6 >= 0.25 (grade C fails)",
        "GNDTII",
    ),
    (
        "CSCR2010_eccentricityRatio",
        "CSCR-2010 eccentricity ratio",
        0.25,
        True,
        "",
        "CSCR-2010: eccentricity <= 0.25 (high risk fails)",
        "CSCR2010",
    ),
    (
        "NTC23_setbackRatio",
        "NTC-23 setback ratio",
        0.4,
        True,
        "",
        "NTC-23: setback ratio <= 0.40",
        "NTC23",
    ),
    (
        "NTC23_holeRatio",
        "NTC-23 hole ratio",
        0.4,
        True,
        "",
        "NTC-23: hole ratio <= 0.40",
        "NTC23",
    ),
    (
        "slendernessBbox",
        "Slenderness (bbox)",
        4.0,
        True,
        "",
        "EC8: slenderness (bbox) <= 4.0",
        "slenderness",
    ),
    (
        "slendernessInertia",
        "Slenderness (inertia)",
        4.0,
        True,
        "",
        "EC8: slenderness (inertia) <= 4.0",
        "slenderness",
    ),
]
SHAPE_COLUMNS = [name for name, *_ in _NORM_SPECS if not name.startswith("slenderness")]
SLENDERNESS_COLUMNS = ["slendernessBbox", "slendernessInertia"]

#: Block position colors: the structural-system paper's (see :mod:`.style`),
#: so the maps, docs figures and paper read the same.
_POSITION_COLORS = dict(_style.POSITION_COLORS)
_POSITION_ORDER = list(_style.POSITION_ORDER)
_POSITION_LABELS = dict(_style.POSITION_LABELS)

_FSI_COLORS = {
    "regular": "#4fbf8f",
    "shape": "#e2793f",
    "eccentricity": "#e2c23f",
    "slenderness": "#c0392b",
}
_FSI_ORDER = ["regular", "shape", "eccentricity", "slenderness"]
_FSI_LABELS = {
    "regular": "Regular",
    "shape": "Irregular: shape",
    "eccentricity": "Irregular: eccentricity",
    "slenderness": "Irregular: slenderness",
}


def _default_label(dataset_id: str) -> str:
    return dataset_id.replace("_", " ").title()


def _shape_index(result) -> np.ndarray:
    """The 4-category shape index (see :func:`.thematic.shape_index`)."""
    from .thematic import shape_index

    return shape_index(result)


def _arrange(datasets, labels, default_dataset):
    """``{label: gdf}`` with the default dataset first (the map opens on the first one)."""
    if isinstance(datasets, gpd.GeoDataFrame):
        return {"Footprints": datasets}
    ids = list(datasets)
    if default_dataset in datasets:
        ids = [default_dataset] + [i for i in ids if i != default_dataset]
    return {(labels or {}).get(i, _default_label(i)): datasets[i] for i in ids}


def build_map(
    datasets: gpd.GeoDataFrame | dict[str, gpd.GeoDataFrame],
    out_html: str | Path | None = None,
    *,
    height_column: str | None = "height",
    labels: dict[str, str] | None = None,
    default_dataset: str | None = None,
    title: str = "Footprint attributes",
    topics: str | list = "auto",
    basemap: str = "satellite",
    arrows: bool = True,
    **kwargs,
):
    """Interactive map of the footprint attributes of one or more layers.

    Computes every column the map shows (see :func:`.thematic.map_columns`) and opens a fancymaps page with
    one Topic per concept. Buildings are extruded when ``height_column`` has values, otherwise flat.

    Args:
        datasets: A footprint GeoDataFrame, or ``{dataset_id: GeoDataFrame}`` for a dataset dropdown.
        out_html: Optional path of a standalone HTML copy.
        height_column: Column with heights in metres, or None for flat buildings.
        labels: ``{dataset_id: display label}`` (default: title-cased id).
        default_dataset: Dataset shown first (default: the first one).
        title: Title shown in the panel.
        topics: ``"auto"`` for :func:`.thematic.thematic_topics`, a list of ``fancymaps.Topic`` or None for none.
        basemap: fancymaps basemap key (default ``"satellite"``).
        arrows: Draw the plan-dimension, axis and contact-force arrows (needs a few extra seconds).
        **kwargs: Passed to ``fancymaps.map_buildings`` (``terrain``, ``pitch``, ``tour``...).

    Returns:
        A ``fancymaps.BuildingMap`` (displays inline in a notebook).
    """
    try:
        import fancymaps as fm
    except ImportError as exc:
        raise ImportError(
            'footprint_attributes.visualization needs fancymaps: pip install "footprint-attributes[visualization]"'
        ) from exc
    from .thematic import map_columns, thematic_topics

    named = _arrange(datasets, labels, default_dataset)
    data = {
        name: map_columns(gdf, height_column, arrows=arrows)
        for name, gdf in named.items()
    }
    first = next(iter(data.values()))
    attributes = fm.auto_attributes(first, generic=True)
    if "shapeIndex" in first.columns:
        attributes.append(
            fm.CategoricalAttribute(
                "shapeIndex", "Shape index", _FSI_COLORS, _FSI_ORDER, _FSI_LABELS
            )
        )
    if topics == "auto":
        topics = thematic_topics(first)
    kwargs.setdefault("all_columns", True)
    return fm.map_buildings(
        data if len(data) > 1 else first,
        height_col=height_column if height_column in first.columns else None,
        attributes=attributes,
        basemap=basemap,
        title=title,
        out_html=out_html,
        topics=topics or None,
        **kwargs,
    )


#: Shared map chrome (``paper_ui.css`` and ``paper_ui.js``) used by the hand-written docs maps.
WEB_DIR = Path(__file__).resolve().parent / "web"
WEB_ASSETS = ("paper_ui.css", "paper_ui.js")


def copy_paper_ui(dest: str | Path) -> None:
    """Copy the shared map chrome (:data:`WEB_ASSETS`) into *dest*."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    for name in WEB_ASSETS:
        (dest / name).write_bytes((WEB_DIR / name).read_bytes())
