"""Regression tests for the fixes originally authored by sol1105 (Martin).

Adapted for the native IOOS checker: no WCRP import or runtime patching.
Origins: ESGF/cc-plugin-wcrp commits c2eb811 and 41d4877, PR #105.
"""

import tracemalloc

import numpy as np
import pytest
from netCDF4 import Dataset

from compliance_checker.cf import _cell_boundaries as blocks
from compliance_checker.cf import util
from compliance_checker.cf.cf_1_6 import CF1_6Check
from compliance_checker.cf.cf_1_7 import CF1_7Check
from compliance_checker.cf.cf_1_8 import CF1_8Check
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


@pytest.mark.parametrize("checker_type", [CF1_8Check, CF1_11Check])
@pytest.mark.parametrize("meaning, expected", [("atlantic_arctic_ocean indian_pacific_ocean", (2, 2)), ("global Neverland", (1, 2)), (None, (0, 1)), ("   ", (0, 1))])
def test_numeric_region_flags(tmp_path, meaning, expected, checker_type):
    with Dataset(tmp_path / "flags.nc", "w") as ds:
        ds.createDimension("cell", 4)
        var = ds.createVariable("basin", "i4", ("cell",), fill_value=-999)
        var.standard_name = "region"
        if meaning is not None:
            var.flag_meanings = meaning
            var.flag_values = np.arange(len(meaning.split()), dtype="i4")
        var[:] = [0, 1, -999, 0]
        result = checker_type().check_geographic_region(ds)[0]
        assert result.value == expected
        assert bool(result.msgs) == (expected[0] != expected[1])


def test_numeric_region_data_are_not_read():
    class Flags:
        name = "basin"
        dtype = np.dtype("i4")
        flag_meanings = "global_ocean atlantic_ocean"
        flag_values = np.array([1, 2], dtype="i4")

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
        assert not results
        assert util.is_geophysical(ds, "depthsl")


@pytest.mark.parametrize(
    "kwargs",
    [
        {"dimension": True},
        {"reference": "coordinates"},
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
        checker = CF1_11Check()
        checker.setup(ds)
        results = checker.check_units(ds)
        assert any("units" in msg for r in results for msg in r.msgs)


@pytest.mark.parametrize("standard_name", ["depth", "height", "altitude"])
@pytest.mark.parametrize("era", [None, "CMIP6", "CMIP7"])
def test_vertical_data_classification_is_project_independent(tmp_path, standard_name, era):
    with Dataset(make_depth(tmp_path / "data.nc", name="measurement", era=era), "a") as ds:
        ds["measurement"].standard_name = standard_name
        assert util.is_geophysical(ds, "measurement")
        assert "measurement" not in util.get_auxiliary_coordinate_variables(ds)
        assert not CF1_11Check().check_dimensional_vertical_coordinate(ds)


@pytest.mark.parametrize("referenced", [False, True])
def test_multidimensional_depth_field_and_auxiliary_coordinate(tmp_path, referenced):
    with Dataset(tmp_path / "depth_field.nc", "w") as ds:
        ds.createDimension("x", 2)
        ds.createDimension("y", 3)
        v = ds.createVariable("measurement", "f4", ("x", "y"))
        v.standard_name = "depth"
        v.units = "m"
        if referenced:
            ds.createVariable("temperature", "f4", ("x", "y")).coordinates = "measurement"
        assert util.is_geophysical(ds, "measurement") is not referenced
        results = CF1_11Check().check_dimensional_vertical_coordinate(ds)
        assert any("positive attribute" in m for r in results for m in r.msgs) is referenced


def test_completely_masked_region_labels_are_skipped(tmp_path):
    with Dataset(tmp_path / "empty_regions.nc", "w") as ds:
        ds.createDimension("region", 2)
        ds.createDimension("strlen", 10)
        v = ds.createVariable("sector", "S1", ("region", "strlen"))
        v.standard_name = "region"
        assert CF1_11Check().check_geographic_region(ds) == []


@pytest.mark.parametrize("checker_type", [CF1_6Check, CF1_7Check])
def test_numeric_regions_require_cf18(tmp_path, checker_type):
    with Dataset(tmp_path / "old_flags.nc", "w") as ds:
        v = ds.createVariable("basin", "i4")
        v.standard_name = "region"
        v.flag_values = np.array([1], dtype="i4")
        v.flag_meanings = "global_ocean"
        assert "CF 1.8" in checker_type().check_geographic_region(ds)[0].msgs[0]


def test_numeric_regions_require_flag_values(tmp_path):
    with Dataset(tmp_path / "no_values.nc", "w") as ds:
        v = ds.createVariable("basin", "i4")
        v.standard_name = "region"
        v.flag_meanings = "global_ocean"
        assert "flag_values" in CF1_11Check().check_geographic_region(ds)[0].msgs[0]


def test_repeated_and_missing_region_labels(tmp_path):
    with Dataset(tmp_path / "repeated.nc", "w") as ds:
        ds.createDimension("cell", 100)
        v = ds.createVariable("region", str, ("cell",))
        v.standard_name = "region"
        v[:] = np.array(["Neverland"] * 100, dtype=object)
        assert len(CF1_11Check().check_geographic_region(ds)[0].msgs) == 1
        v[:] = np.array([""] * 100, dtype=object)
        assert CF1_11Check().check_geographic_region(ds) == []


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


@pytest.mark.parametrize("units, positive", [("Pa", None), ("m", "down"), ("m", "up")])
def test_valid_true_vertical_coordinates_still_pass(tmp_path, units, positive):
    with Dataset(make_depth(tmp_path / "lev.nc", name="lev", variable_id="tas", dimension=True, units=units, positive=positive)) as ds:
        results = CF1_11Check().check_dimensional_vertical_coordinate(ds)
        assert not [m for r in results for m in r.msgs]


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


def test_scalar_and_flag_char_and_blank_region_variables(tmp_path):
    with Dataset(tmp_path / "scalar_s1.nc", "w") as ds:
        v = ds.createVariable("sector", "S1")
        v.standard_name = "region"
        assert CF1_11Check().check_geographic_region(ds) == []

    with Dataset(tmp_path / "char_flags.nc", "w") as ds:
        ds.createDimension("cell", 2)
        v = ds.createVariable("sector", "S1", ("cell",))
        v.standard_name = "region"
        v.flag_values = np.array([b"a", b"p"], dtype="S1")
        v.flag_meanings = "atlantic_ocean pacific_ocean"
        v[:] = np.array([b"a", b"p"], dtype="S1")
        assert CF1_11Check().check_geographic_region(ds)[0].value == (2, 2)
        assert "CF 1.8" in CF1_6Check().check_geographic_region(ds)[0].msgs[0]

    with Dataset(tmp_path / "blank_str.nc", "w") as ds:
        ds.createDimension("cell", 2)
        v = ds.createVariable("sector", str, ("cell",))
        v.standard_name = "region"
        v[:] = np.array(["   ", ""], dtype=object)
        results = CF1_11Check().check_geographic_region(ds)
        assert len(results) == 1
        assert results[0].value == (0, 1)


def test_bathymetry_with_positive_and_extra_whitespace_coordinates(tmp_path):
    with Dataset(tmp_path / "bathymetry.nc", "w") as ds:
        ds.createDimension("y", 2)
        ds.createDimension("x", 3)
        ds.createDimension("t", 2)
        for name, units in (("lat", "degrees_north"), ("lon", "degrees_east")):
            c = ds.createVariable(name, "f4", ("y", "x"))
            c.units = units
        deptho = ds.createVariable("deptho", "f4", ("y", "x"))
        deptho.standard_name = "sea_floor_depth_below_geoid"
        deptho.units = "m"
        deptho.positive = "down"
        deptho.coordinates = "  lat   lon  "

        flux = ds.createVariable("flux", "f4", ("t",))
        flux.units = "W m-2"
        flux.positive = "up"

        aux = util.get_auxiliary_coordinate_variables(ds)
        assert set(aux) == {"lat", "lon"}
        assert util.is_geophysical(ds, "deptho") is True
        assert util.is_geophysical(ds, "flux") is True

        checker = CF1_11Check()
        checker.setup(ds)
        assert {"lat", "lon"} <= checker.coord_data_vars
        assert "" not in checker.coord_data_vars
        assert not [m for r in checker.check_dimensional_vertical_coordinate(ds) for m in r.msgs]


def test_s1_nul_followed_by_spaces_and_regular_grid_bathymetry(tmp_path):
    with Dataset(tmp_path / "s1_nul_space.nc", "w") as ds:
        ds.createDimension("strlen", 16)
        v = ds.createVariable("region", "S1", ("strlen",))
        v.standard_name = "region"
        v[:] = np.array(list("atlantic_ocean\x00 "), dtype="S1")
        results = CF1_11Check().check_geographic_region(ds)
        assert len(results) == 1
        assert results[0].value == (1, 1)
        assert results[0].msgs == []

    with Dataset(tmp_path / "regular_deptho.nc", "w") as ds:
        ds.createDimension("lat", 2)
        ds.createDimension("lon", 3)
        lat = ds.createVariable("lat", "f4", ("lat",))
        lat.units = "degrees_north"
        lat.standard_name = "latitude"
        lon = ds.createVariable("lon", "f4", ("lon",))
        lon.units = "degrees_east"
        lon.standard_name = "longitude"
        deptho = ds.createVariable("deptho", "f4", ("lat", "lon"))
        deptho.standard_name = "sea_floor_depth_below_geoid"
        deptho.units = "m"
        deptho.positive = "down"

        assert util.is_geophysical(ds, "deptho") is True
        assert "deptho" not in util.get_auxiliary_coordinate_variables(ds)
        assert not CF1_11Check().check_dimensional_vertical_coordinate(ds)
