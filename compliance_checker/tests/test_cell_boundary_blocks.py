"""Regression tests for blockwise cell-boundary validation."""

import tracemalloc

import numpy as np
import pytest
from netCDF4 import Dataset

from compliance_checker.cf import CF1_7Check, CF1_11Check
from compliance_checker.cf import _cell_boundaries as blocks


def make_bounds(path, centers, bounds, longitude=False, compressed=False):
    centers = np.ma.asarray(centers, dtype="f8")
    bounds = np.asarray(bounds, dtype="f8")
    with Dataset(path, "w") as ds:
        dims = tuple(f"d{i}" for i in range(centers.ndim))
        for dim, size in zip(dims, centers.shape, strict=True):
            ds.createDimension(dim, size)
        ds.createDimension("nv", bounds.shape[-1])
        var = ds.createVariable("coord", "f8", dims)
        var.standard_name = "longitude" if longitude else "latitude"
        var.units = "degrees_east" if longitude else "degrees_north"
        var.bounds = "vertices"
        var[:] = centers
        bnd = ds.createVariable("vertices", "f8", dims + ("nv",), zlib=compressed)
        bnd[:] = bounds
        ds.createVariable("data", "f4", dims).coordinates = "coord"
    return path


BOUNDS_CASES = [
    ([0.5, 1.5], [[0, 1], [1, 2]], False, 0),
    ([0.5, 2, 2.5, 4], [[0, 1], [0, 1], [2, 3], [2, 3]], False, 2),
    ([0.5, 2], [[1, 0], [1, 0]], False, 1),
    ([0, 2], [[0, 1], [1, 2]], False, 0),
    ([0.5, 5], [[0, 1, 1, 0], [0, 1, 1, 0]], False, 1),
    ([179.5, -179.5, 0], [[179, -180], [180, -179], [10, 20]], True, 1),
    ([[0.5, 1.5], [2.5, 9]], [[[0, 1], [1, 2]], [[2, 3], [3, 4]]], False, 1),
]


@pytest.mark.parametrize("case", BOUNDS_CASES)
@pytest.mark.parametrize("chunk_values", [2, 262144])
@pytest.mark.parametrize("checker_type", [CF1_7Check, CF1_11Check])
def test_blockwise_bounds_results(tmp_path, monkeypatch, case, chunk_values, checker_type):
    monkeypatch.setattr(blocks, "_CELL_BOUNDARY_CHUNK_VALUES", chunk_values)
    centers, bounds, longitude, bad = case
    path = make_bounds(tmp_path / "bounds.nc", centers, bounds, longitude)
    with Dataset(path) as ds:
        results = checker_type().check_cell_boundaries_interval(ds)
    assert len(results) == 1
    assert results[0].value is (bad == 0)
    assert results[0].msgs == ([f"{bad} point(s) specified by the coordinate variable 'coord' lie outside the bounding box of the associated boundary variable 'vertices'"] if bad else [])


@pytest.mark.parametrize("shape", [(7,), (3, 5), (2, 3, 4), ()])
@pytest.mark.parametrize("chunk_values", [1, 3, 8, 1000])
def test_slices_visit_each_cell_once(monkeypatch, shape, chunk_values):
    monkeypatch.setattr(blocks, "_CELL_BOUNDARY_CHUNK_VALUES", chunk_values)
    visits = np.zeros(shape, dtype=int)
    for selection in blocks._cell_boundary_slices(shape, 2):
        assert visits[selection].size <= max(1, chunk_values // 2)
        visits[selection] += 1
    assert (visits == 1).all()


def test_masked_centers_do_not_count_as_outside(tmp_path, monkeypatch):
    monkeypatch.setattr(blocks, "_CELL_BOUNDARY_CHUNK_VALUES", 2)
    centers = np.ma.array([0.5, 99, 2.5], mask=[False, True, False])
    path = make_bounds(tmp_path / "masked.nc", centers, [[0, 1], [1, 2], [2, 3]])
    with Dataset(path) as ds:
        results = CF1_7Check().check_cell_boundaries_interval(ds)
    assert results[0].value is True


def test_chunk_cache_is_restored(tmp_path):
    centers = np.arange(100) + 0.5
    path = make_bounds(tmp_path / "cache.nc", centers, np.stack([centers - 0.5, centers + 0.5], -1), compressed=True)
    with Dataset(path) as ds:
        bnd = ds["vertices"]
        bnd.set_var_chunk_cache(1, 1, 0.5)
        before = bnd.get_var_chunk_cache()
        CF1_7Check().check_cell_boundaries_interval(ds)
        assert bnd.get_var_chunk_cache() == before


def test_large_bounds_have_bounded_numpy_memory(tmp_path):
    count = 1_000_000
    centers = np.arange(count, dtype="f8") + 0.5
    path = make_bounds(tmp_path / "large.nc", centers, centers[:, None] + np.linspace(-0.5, 0.5, 4))
    with Dataset(path) as ds:
        tracemalloc.start()
        try:
            result = CF1_7Check().check_cell_boundaries_interval(ds)
            peak = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
    assert result[0].value is True
    assert peak < count * 4 * 8 / 2


def test_large_hdf5_chunks_do_not_request_unbounded_cache():
    class LargeChunk:
        dtype = np.dtype("f8")
        shape = (5_000_000, 4)
        requested = None

        def chunking(self):
            return self.shape

        def get_var_chunk_cache(self):
            return (1024, 521, 0.75)

        def set_var_chunk_cache(self, size, nelems, preemption):
            self.requested = size

    v = LargeChunk()
    assert blocks._enlarge_chunk_cache(v) == (1024, 521, 0.75)
    assert v.requested == 64 * 1024 * 1024


def test_longitude_unwrapping_preserves_masked_bounds(tmp_path):
    path = tmp_path / "masked_lon_bnds.nc"
    with Dataset(path, "w") as ds:
        ds.createDimension("cell", 2)
        ds.createDimension("nv", 2)
        lon = ds.createVariable("lon", "f8", ("cell",), fill_value=1.0e20)
        lon.standard_name = "longitude"
        lon.units = "degrees_east"
        lon.bounds = "lon_bnds"
        lon_data = np.ma.masked_all((2,), dtype="f8")
        lon_data[0] = 179.5
        lon[:] = lon_data

        lon_bnds = ds.createVariable("lon_bnds", "f8", ("cell", "nv"), fill_value=1.0e20)
        bnds_data = np.ma.masked_all((2, 2), dtype="f8")
        bnds_data[0] = [179.0, -180.0]
        lon_bnds[:] = bnds_data
        ds.createVariable("data", "f4", ("cell",)).coordinates = "lon"
    with Dataset(path) as ds:
        results = CF1_11Check().check_cell_boundaries_interval(ds)
    assert len(results) == 1
    assert results[0].value is True
    assert results[0].msgs == []


@pytest.mark.parametrize("chunk_values", [2, 262144])
def test_partly_masked_bounds_do_not_depend_on_block_size(tmp_path, monkeypatch, chunk_values):
    monkeypatch.setattr(blocks, "_CELL_BOUNDARY_CHUNK_VALUES", chunk_values)
    path = make_bounds(tmp_path / "partial_mask.nc", [179.5, 50], [[179, -180], [0, 0]], longitude=True)
    with Dataset(path, "a") as ds:
        ds["vertices"][:] = np.ma.array([[179, -180], [0, 0]], mask=[[False, False], [False, True]])
    with Dataset(path) as ds:
        result = CF1_7Check().check_cell_boundaries_interval(ds)[0]
    assert result.value is False
    assert result.msgs == ["1 point(s) specified by the coordinate variable 'coord' lie outside the bounding box of the associated boundary variable 'vertices'"]
