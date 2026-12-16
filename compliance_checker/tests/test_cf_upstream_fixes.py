"""Regression tests for the fixes originally authored by sol1105 (Martin).

Adapted for the native IOOS checker: no WCRP import or runtime patching.
Origins: ESGF/cc-plugin-wcrp commits c2eb811 and 41d4877, PR #105.
"""

import tracemalloc

import numpy as np
import pytest
from netCDF4 import Dataset

from compliance_checker.cf import _cell_boundaries as blocks
from compliance_checker.cf.cf_1_6 import CF1_6Check
from compliance_checker.cf.cf_1_7 import CF1_7Check
from compliance_checker.cf.cf_1_11 import CF1_11Check


@pytest.mark.parametrize("checker_type", [CF1_6Check, CF1_11Check])
@pytest.mark.parametrize("storage", ["char", "string"])
@pytest.mark.parametrize("multiple", [False, True])
@pytest.mark.parametrize("padding", ["", "\x00\x00", "  "])
@pytest.mark.parametrize("invalid", [False, True])
def test_region_labels(tmp_path, checker_type, storage, multiple, padding, invalid):
    names = ["Neverland" if invalid else "atlantic_ocean"]
    if multiple:
        names.insert(0, "global_ocean")
    path = tmp_path / "regions.nc"
    with Dataset(path, "w") as ds:
        ds.createDimension("region", len(names))
        dims = ("region",) if multiple else ()
        if storage == "char":
            width = max(map(len, names)) + len(padding)
            ds.createDimension("strlen", width)
            var = ds.createVariable("sector", "S1", dims + ("strlen",))
            chars = np.array([list(n.ljust(width, padding[0] if padding else "\x00")) for n in names], dtype="S1")
            var[:] = chars if multiple else chars[0]
        else:
            var = ds.createVariable("sector", str, dims)
            if multiple:
                var[:] = np.array([n + padding for n in names], dtype=object)
            else:
                var[()] = names[0] + padding
        var.standard_name = "region"
    with Dataset(path) as ds:
        results = checker_type().check_geographic_region(ds)
    assert len(results) == 1
    assert results[0].value == (len(names) - int(invalid), len(names))
    assert results[0].msgs == (["6.1.1 'Neverland' specified by 'sector' is not a valid region"] if invalid else [])


@pytest.mark.parametrize("meaning, expected", [("atlantic_arctic_ocean indian_pacific_ocean", (2, 2)), ("global Neverland", (1, 2)), (None, (0, 1)), ("   ", (0, 1))])
def test_numeric_region_flags(tmp_path, meaning, expected):
    with Dataset(tmp_path / "flags.nc", "w") as ds:
        ds.createDimension("cell", 4)
        var = ds.createVariable("basin", "i4", ("cell",), fill_value=-999)
        var.standard_name = "region"
        if meaning is not None:
            var.flag_meanings = meaning
            var.flag_values = np.arange(len(meaning.split()), dtype="i4")
        var[:] = [0, 1, -999, 0]
        result = CF1_11Check().check_geographic_region(ds)[0]
        assert result.value == expected
        assert bool(result.msgs) == (expected[0] != expected[1])


def test_numeric_region_data_are_not_read():
    class Flags:
        name = "basin"
        dtype = np.dtype("i4")
        flag_meanings = "global_ocean atlantic_ocean"

        def __getitem__(self, selection):
            raise AssertionError("Numeric flag arrays must not be read")

    class FakeDataset:
        def get_variables_by_attributes(self, **kwargs):
            return [Flags()]

    result = CF1_11Check().check_geographic_region(FakeDataset())[0]
    assert result.value == (2, 2)


def test_masked_labels_are_not_invalid_regions(tmp_path):
    with Dataset(tmp_path / "masked.nc", "w") as ds:
        ds.createDimension("region", 2)
        ds.createDimension("strlen", 14)
        var = ds.createVariable("sector", "S1", ("region", "strlen"))
        var.standard_name = "region"
        values = np.ma.masked_all((2, 14), dtype="S1")
        values[0] = list("atlantic_ocean")
        var[:] = values
        result = CF1_11Check().check_geographic_region(ds)[0]
        assert result.value == (1, 1)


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


def make_depth(path, *, name="depthsl", variable_id="depthsl", era="CMIP7", units="m", reference=None, dimension=False, axis=None, positive=None):
    with Dataset(path, "w") as ds:
        ds.variable_id = variable_id
        if era is not None:
            ds.mip_era = era
        dim = name if dimension else "cell"
        ds.createDimension(dim, 2)
        var = ds.createVariable(name, "f4", (dim,))
        var.standard_name = "depth"
        if units is not None:
            var.units = units
        if axis is not None:
            var.axis = axis
        if positive is not None:
            var.positive = positive
        if reference:
            other = ds.createVariable("other", "f4", (dim,))
            setattr(other, reference, f"a: {name}" if reference == "formula_terms" else name)
    return path


@pytest.mark.parametrize("checker_type", [CF1_6Check, CF1_11Check])
def test_depthsl_data_do_not_require_positive(tmp_path, checker_type):
    with Dataset(make_depth(tmp_path / "depthsl.nc")) as ds:
        results = checker_type().check_dimensional_vertical_coordinate(ds)
        assert results
        assert all(r.value == (1, 1) and not r.msgs for r in results)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"variable_id": "tos"},
        {"era": "CMIP6"},
        {"era": None},
        {"name": "deptho", "variable_id": "deptho"},
        {"dimension": True},
        {"reference": "coordinates"},
        {"reference": "bounds"},
        {"reference": "climatology"},
        {"reference": "formula_terms"},
        {"axis": "Z"},
        {"positive": "sideways"},
    ],
)
def test_vertical_exception_cannot_hide_coordinates(tmp_path, kwargs):
    with Dataset(make_depth(tmp_path / "depth.nc", **kwargs)) as ds:
        results = CF1_11Check().check_dimensional_vertical_coordinate(ds)
        assert any("positive attribute" in msg for r in results for msg in r.msgs)


def test_depthsl_still_requires_units(tmp_path):
    with Dataset(make_depth(tmp_path / "depth.nc", units=None)) as ds:
        results = CF1_11Check().check_dimensional_vertical_coordinate(ds)
        assert any("units must be defined" in msg for r in results for msg in r.msgs)


@pytest.mark.parametrize("units, positive", [("Pa", None), ("m", "down"), ("m", "up")])
def test_valid_true_vertical_coordinates_still_pass(tmp_path, units, positive):
    with Dataset(make_depth(tmp_path / "lev.nc", name="lev", variable_id="tas", dimension=True, units=units, positive=positive)) as ds:
        results = CF1_11Check().check_dimensional_vertical_coordinate(ds)
        assert not [m for r in results for m in r.msgs]
