"""Flat comparison map: the same list of colour-by columns for one or more footprint layers.

A thin helper on top of fancymaps for the case where the columns are already computed (for example by
:func:`footprint_attributes.run`) and you only want to look at them. For the full thematic map, with norm
charts, arrows and one topic per concept, use :func:`footprint_attributes.visualization.build_map`.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd


def _default_label(dataset_id: str) -> str:
    return dataset_id.replace("_", " ").title()


def build_comparison_map(
    datasets: gpd.GeoDataFrame | dict[str, gpd.GeoDataFrame],
    layers: list[dict] | list[str],
    *,
    popup_columns: list[str] | None = None,
    labels: dict[str, str] | None = None,
    height_column: str | None = None,
    title: str = "Comparison",
    basemap: str = "satellite",
    out_html: str | Path | None = None,
    **kwargs,
):
    """Flat (2D) fancymaps map with a "Color by" list and a dataset dropdown.

    Args:
        datasets: A GeoDataFrame, or ``{dataset_id: GeoDataFrame}`` (one dropdown entry each).
        layers: Columns to colour by. Each item is a column name or a dict with ``column`` (and an optional
            ``active=True`` on the one shown first). Other keys of the dict are ignored.
        popup_columns: Columns shown when a building is clicked (default: the layer columns).
        labels: ``{dataset_id: label}`` override (default: title-cased id).
        height_column: Column with heights in metres, or None for flat buildings.
        title: Title shown in the panel.
        basemap: fancymaps basemap key.
        out_html: Optional path of a standalone HTML copy.
        **kwargs: Passed to ``fancymaps.map_buildings``.

    Returns:
        A ``fancymaps.BuildingMap``.
    """
    import fancymaps as fm

    items = [{"column": x} if isinstance(x, str) else dict(x) for x in layers]
    columns = [x["column"] for x in items]
    start = next((x["column"] for x in items if x.get("active")), columns[0])
    if isinstance(datasets, gpd.GeoDataFrame):
        data = datasets
    else:
        data = {
            (labels or {}).get(k, _default_label(k)): v for k, v in datasets.items()
        }
    first = next(iter(data.values())) if isinstance(data, dict) else data
    present = [c for c in columns if c in first.columns]
    topic = fm.Topic(
        "Columns",
        start,
        present,
        "2d",
        [],
        popup=popup_columns or present,
        default_rasters=[],
        description="Flat view of the selected columns.",
    )
    return fm.map_buildings(
        data,
        color_by=start,
        height_col=height_column if height_column in first.columns else None,
        attributes=fm.auto_attributes(first, generic=True),
        basemap=basemap,
        title=title,
        out_html=out_html,
        topics=[topic],
        **kwargs,
    )
