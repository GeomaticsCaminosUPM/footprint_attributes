"""Smoke tests for the fancymaps based maps (skipped without the extra)."""

import pytest

pytest.importorskip("fancymaps")

from footprint_attributes.testing_shapes import corner_triplet_gdf, lateral_pair_gdf
from footprint_attributes.visualization import arrow_columns, build_map, map_columns


def test_map_columns_adds_arrow_columns():
    out = map_columns(lateral_pair_gdf())
    assert len(out) == 2
    assert any(c.startswith("_") for c in out.columns)


def test_build_map_writes_html(tmp_path):
    out = tmp_path / "map.html"
    build_map({"a": lateral_pair_gdf(), "b": corner_triplet_gdf()}, out)
    assert out.exists() and out.stat().st_size > 10_000


def test_arrow_columns_importable():
    assert callable(arrow_columns)
