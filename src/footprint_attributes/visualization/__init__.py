"""
footprint_attributes.visualization
===================================

Interactive maps of this package's outputs, built with fancymaps:

- :func:`build_map` computes the shape indices, block position, plan sizes and arrows of one or more
  footprint layers and opens one map with a Topic per concept (Block position, Building sizes, Direction,
  one Shape topic per norm, Eccentricity, Slenderness), norm charts in the Plots tab and a building popup.
- :func:`build_comparison_map` shows already computed columns as a flat map with a "Color by" list.
- :func:`map_columns` and :func:`thematic_topics` are the two halves of :func:`build_map`, for when you
  want to pass your own options to ``fancymaps.map_buildings``.

Requires the ``visualization`` extra::

    pip install "footprint-attributes[visualization]"

Example
-------
>>> import geopandas as gpd
>>> from footprint_attributes.visualization import build_map
>>> build_map(gpd.read_file("footprints.gpkg"), "map.html", height_column="height")
"""

from __future__ import annotations

from .comparison_map import build_comparison_map
from .maps import build_map
from .thematic import arrow_columns, map_columns, thematic_topics

__all__ = [
    "build_map",
    "build_comparison_map",
    "map_columns",
    "thematic_topics",
    "arrow_columns",
]
