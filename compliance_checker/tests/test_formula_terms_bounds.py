"""Regression cases for parametric coordinate bounds, CF 1.7 section 7.1."""

import numpy as np
import pytest
from netCDF4 import Dataset

from compliance_checker.cf import util
from compliance_checker.cf.cf_1_6 import CF1_6Check
from compliance_checker.cf.cf_1_7 import CF1_7Check
from compliance_checker.cf.cf_1_11 import CF1_11Check
from compliance_checker.tests.helpers import MockVariable


@pytest.fixture
def hybrid_bounds(tmp_path):
    with Dataset(tmp_path / "hybrid.nc", "w") as ds:
        ds.createDimension("lev", 2)
        ds.createDimension("nv", 2)
        lev = ds.createVariable("lev", "f8", ("lev",))
        lev.standard_name = "atmosphere_hybrid_sigma_pressure_coordinate"
        lev.units = "1"
        lev.positive = "down"
        lev.bounds = "lev_bnds"
        lev.formula_terms = "ap: ap b: b ps: ps"
        bounds = ds.createVariable("lev_bnds", "f8", ("lev", "nv"))
        bounds.formula_terms = "ap: ap_bnds b: b_bnds ps: ps"
        for name in ("ap", "b"):
            ds.createVariable(name, "f8", ("lev",))
            ds.createVariable(name + "_bnds", "f8", ("lev", "nv"))
        ds.createVariable("ps", "f8")
        yield ds


@pytest.mark.parametrize("checker_type", [CF1_7Check, CF1_11Check])
def test_coordinate_bounds_allow_distinct_formula_variables(hybrid_bounds, checker_type):
    checker = checker_type(options={"enable_appendix_a_checks": None})
    checker.setup(hybrid_bounds)
    results = checker.check_appendix_a(hybrid_bounds)
    assert not [m for r in results for m in r.msgs if "formula_terms" in m]
    assert not [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]


def test_formula_terms_still_rejected_on_unrelated_data(hybrid_bounds):
    data = hybrid_bounds.createVariable("unrelated", "f8", ("lev",))
    data.formula_terms = "ap: ap b: b ps: ps"
    checker = CF1_11Check(options={"enable_appendix_a_checks": None})
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_appendix_a(hybrid_bounds) for m in r.msgs]
    assert any('"formula_terms"' in m and '"unrelated"' in m for m in messages)


def test_bounds_formula_terms_still_required(hybrid_bounds):
    hybrid_bounds.variables["lev_bnds"].delncattr("formula_terms")
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("must also have 'formula_terms'" in m for m in messages)


def test_cf16_appendix_behavior_unchanged(hybrid_bounds):
    checker = CF1_6Check(options={"enable_appendix_a_checks": None})
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_appendix_a(hybrid_bounds) for m in r.msgs]
    assert any('"formula_terms"' in m and '"lev_bnds"' in m for m in messages)


def test_other_shared_attributes_still_must_agree(hybrid_bounds):
    hybrid_bounds.variables["lev_bnds"].units = "m"
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("attr 'units'" in m and "does not agree" in m for m in messages)


def test_distinct_vertex_dimension_names_are_allowed(hybrid_bounds):
    ds = hybrid_bounds
    ds.createDimension("bnds", 2)
    ds.createVariable("ap_edges", "f8", ("lev", "bnds"))
    ds["lev_bnds"].formula_terms = "ap: ap_edges b: b_bnds ps: ps"
    assert not CF1_11Check._check_bounds_formula_terms(ds, ds["lev"], ds["lev_bnds"])


def test_wrong_vertex_dimension_size_is_rejected(hybrid_bounds):
    ds = hybrid_bounds
    ds.createDimension("wrong", 3)
    ds.createVariable("ap_edges", "f8", ("lev", "wrong"))
    ds["lev_bnds"].formula_terms = "ap: ap_edges b: b_bnds ps: ps"
    assert CF1_11Check._check_bounds_formula_terms(ds, ds["lev"], ds["lev_bnds"])


@pytest.mark.parametrize("attribute", ["long_name", "comment", "actual_range"])
def test_non_inherited_bounds_attributes_can_differ(hybrid_bounds, attribute):
    setattr(hybrid_bounds["lev"], attribute, [0.0, 1.0] if attribute == "actual_range" else "levels")
    setattr(hybrid_bounds["lev_bnds"], attribute, [-0.5, 1.5] if attribute == "actual_range" else "edges")
    assert not [m for r in CF1_11Check().check_cell_boundaries(hybrid_bounds) for m in r.msgs]


@pytest.mark.parametrize("same", [True, False])
def test_array_valued_inherited_attribute_comparison(hybrid_bounds, same):
    hybrid_bounds["lev"].month_lengths = np.array([30] * 12)
    hybrid_bounds["lev_bnds"].month_lengths = np.array([30 if same else 31] * 12)
    messages = [m for r in CF1_11Check().check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("does not agree" in m for m in messages) is not same


@pytest.mark.parametrize("checker_type", [CF1_7Check, CF1_11Check])
@pytest.mark.parametrize(
    "formula, expected",
    [
        ("ap: ap_bnds b: b_bnds", "same terms"),
        ("sigma: ap_bnds eta: b_bnds depth: ps", "same terms"),
        ("ap: absent b: b_bnds ps: ps", "not present"),
        ("ap: ap_bnds b: b_bnds ps: ps ps: ps", "duplicate terms"),
        ("ap: ap_bnds b: b_bnds ps:", "well-formed"),
        ("", "non-empty"),
        (42, "well-formed"),
        ("ap: ap b: b_bnds ps: ps", "different variable"),
        ("ap: ps b: b_bnds ps: ps", "must have dimensions"),
        ("ap: ap_bnds b: b_bnds ps: ap", "does not depend"),
    ],
)
def test_invalid_bounds_formulas_are_rejected(hybrid_bounds, checker_type, formula, expected):
    hybrid_bounds["lev_bnds"].formula_terms = formula
    checker = checker_type()
    checker.setup(hybrid_bounds)
    results = checker.check_cell_boundaries(hybrid_bounds)
    assert any("lev_bnds:formula_terms" in m and expected in m for r in results for m in r.msgs)
    assert any(r.value is False for r in results)


@pytest.mark.parametrize("checker_type", [CF1_7Check, CF1_11Check])
def test_term_order_and_whitespace_are_not_significant(hybrid_bounds, checker_type):
    hybrid_bounds["lev_bnds"].formula_terms = "  ps: ps   b: b_bnds ap: ap_bnds  "
    checker = checker_type()
    checker.setup(hybrid_bounds)
    assert not [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]


@pytest.mark.parametrize("checker_type", [CF1_7Check, CF1_11Check])
def test_optional_coefficient_bounds_must_agree(hybrid_bounds, checker_type):
    hybrid_bounds["ap"].bounds = "b_bnds"
    checker = checker_type()
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("inconsistent with ap:bounds" in m for m in messages)


def test_correct_optional_coefficient_bounds_are_allowed(hybrid_bounds):
    for name in ("ap", "b"):
        hybrid_bounds[name].bounds = name + "_bnds"
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    assert not [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]


def test_coefficients_require_the_same_vertex_count(hybrid_bounds):
    hybrid_bounds.createDimension("other_nv", 3)
    hybrid_bounds.createVariable("bad_ap_bnds", "f8", ("lev", "other_nv"))
    hybrid_bounds["lev_bnds"].formula_terms = "ap: bad_ap_bnds b: b_bnds ps: ps"
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    messages = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("lev_bnds:formula_terms" in m and "must have dimensions" in m for m in messages)


def test_formula_terms_bounds_are_not_geophysical(tmp_path):
    with Dataset(tmp_path / "hybrid_ps.nc", "w") as ds:
        ds.createDimension("lev", 2)
        ds.createDimension("lat", 2)
        ds.createDimension("nv", 2)
        lev = ds.createVariable("lev", "f8", ("lev",))
        lev.standard_name = "atmosphere_hybrid_sigma_pressure_coordinate"
        lev.units = "1"
        lev.positive = "down"
        lev.bounds = "lev_bnds"
        lev.formula_terms = "ap: ap b: b ps: ps"
        bounds = ds.createVariable("lev_bnds", "f8", ("lev", "nv"))
        bounds.formula_terms = "ap: ap_bnds b: b_bnds ps: ps"
        for name in ("ap", "b"):
            ds.createVariable(name, "f8", ("lev",))
            ds.createVariable(name + "_bnds", "f8", ("lev", "nv"))
        ds.createVariable("lat", "f8", ("lat",)).units = "degrees_north"
        ps = ds.createVariable("ps", "f8", ("lat",))
        ps.units = "Pa"
        assert util.is_geophysical(ds, "ap_bnds") is False
        assert util.is_geophysical(ds, "b_bnds") is False
        assert util.is_geophysical(ds, "ps") is True


def test_formula_terms_supports_ascii_punctuation_groups_and_self_sigma(tmp_path):
    with Dataset(tmp_path / "punct_group.nc", "w") as ds:
        ds.createDimension("lev", 2)
        ds.createDimension("nv", 2)
        lev = ds.createVariable("lev", "f8", ("lev",))
        lev.standard_name = "atmosphere_hybrid_sigma_pressure_coordinate"
        lev.units = "1"
        lev.bounds = "lev_bnds"
        lev.formula_terms = "ap: ap-1.0 b: b ps: /ancillary/ps"
        lev_bnds = ds.createVariable("lev_bnds", "f8", ("lev", "nv"))
        lev_bnds.formula_terms = "ap: ap-1.0_bnds b: b_bnds ps: /ancillary/ps"
        ds.createVariable("ap-1.0", "f8", ("lev",)).units = "Pa"
        ds.createVariable("ap-1.0_bnds", "f8", ("lev", "nv")).units = "Pa"
        ds.createVariable("b", "f8", ("lev",))
        ds.createVariable("b_bnds", "f8", ("lev", "nv"))
        ancillary = ds.createGroup("ancillary")
        ancillary.createVariable("ps", "f8")
        checker = CF1_11Check()
        checker.setup(ds)
        assert not [m for r in checker.check_cell_boundaries(ds) for m in r.msgs]

    with Dataset(tmp_path / "ocean_sigma.nc", "w") as ds:
        ds.createDimension("sigma", 2)
        ds.createDimension("nv", 2)
        sigma = ds.createVariable("sigma", "f8", ("sigma",))
        sigma.standard_name = "ocean_sigma_coordinate"
        sigma.bounds = "sigma_bnds"
        sigma.formula_terms = "sigma: sigma eta: eta depth: depth"
        sigma_bnds = ds.createVariable("sigma_bnds", "f8", ("sigma", "nv"))
        sigma_bnds.formula_terms = "sigma: sigma_bnds eta: eta depth: depth"
        ds.createVariable("eta", "f8")
        ds.createVariable("depth", "f8")
        checker = CF1_11Check()
        checker.setup(ds)
        assert not [m for r in checker.check_cell_boundaries(ds) for m in r.msgs]


def test_formula_terms_rejects_reuse_bad_dtype_and_attr_mismatch(hybrid_bounds):
    # Reusing parent boundary lev_bnds for another term
    hybrid_bounds["lev_bnds"].formula_terms = "ap: lev_bnds b: b_bnds ps: ps"
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    msgs = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("must not reference parent boundary variable" in m for m in msgs)

    # Mismatched units attribute on coefficient boundary
    hybrid_bounds["lev_bnds"].formula_terms = "ap: ap_bnds b: b_bnds ps: ps"
    hybrid_bounds["ap"].units = "Pa"
    hybrid_bounds["ap_bnds"].units = "hPa"
    msgs = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("attribute 'units' must match 'ap'" in m for m in msgs)

    # Non-numeric coefficient boundary
    hybrid_bounds["ap_bnds"].units = "Pa"
    hybrid_bounds.createVariable("str_bnds", "S1", ("lev", "nv"))
    hybrid_bounds["b"].bounds = "str_bnds"
    hybrid_bounds["lev_bnds"].formula_terms = "ap: ap_bnds b: str_bnds ps: ps"
    msgs = [m for r in checker.check_cell_boundaries(hybrid_bounds) for m in r.msgs]
    assert any("must have a numeric data type" in m for m in msgs)


def test_multidim_coord_formula_terms_still_validates_bounds(tmp_path):
    with Dataset(tmp_path / "multidim_formula.nc", "w") as ds:
        ds.createDimension("time", 2)
        ds.createDimension("lev", 3)
        ds.createDimension("nv", 2)
        ds.createDimension("bad_nv", 4)
        z = ds.createVariable("z", "f8", ("time", "lev"))
        z.bounds = "z_bnds"
        z.formula_terms = "a: a b: b ps: ps"
        z_bnds = ds.createVariable("z_bnds", "f8", ("time", "lev", "nv"))
        z_bnds.formula_terms = "a: a_bnds b: b_bnds ps: ps"
        ds.createVariable("a", "f8", ("lev",))
        ds.createVariable("a_bnds", "f8", ("lev", "bad_nv"))
        ds.createVariable("b", "f8", ("lev",))
        ds.createVariable("b_bnds", "f8", ("lev", "nv"))
        ds.createVariable("ps", "f8", ("time",))
        checker = CF1_11Check()
        checker.setup(ds)
        msgs = [m for r in checker.check_cell_boundaries(ds) for m in r.msgs]
        assert any("a_bnds" in m and "must have dimensions" in m for m in msgs)


def test_check_bounds_inherit_attributes_array_attrs(tmp_path):
    with Dataset(tmp_path / "array_attr.nc", "w") as ds:
        ds.createDimension("time", 2)
        ds.createDimension("nv", 2)
        t = ds.createVariable("time", "f8", ("time",))
        t.units = "days since 2000-01-01"
        t.calendar = "365_day"
        t.month_lengths = np.array([31, 28, 31], dtype="i4")
        t.bounds = "time_bnds"
        tb = ds.createVariable("time_bnds", "f8", ("time", "nv"))
        tb.units = "days since 2000-01-01"
        tb.calendar = "365_day"
        tb.month_lengths = np.array([31, 28, 31], dtype="i4")
        checker_eq = CF1_11Check()
        checker_eq.setup(ds)
        res = checker_eq.check_bounds_inherit_attributes(ds)
        assert not [m for r in res for m in r.msgs if "non matching" in m]

        tb.month_lengths = np.array([31, 28, 31], dtype="i8")
        checker_dtype = CF1_11Check()
        checker_dtype.setup(ds)
        res_bad_dtype = checker_dtype.check_bounds_inherit_attributes(ds)
        assert any("non matching" in m and "month_lengths" in m for r in res_bad_dtype for m in r.msgs)

        tb.month_lengths = np.array([31, 29, 31], dtype="i4")
        checker_val = CF1_11Check()
        checker_val.setup(ds)
        res_bad_val = checker_val.check_bounds_inherit_attributes(ds)
        assert any("non matching" in m and "month_lengths" in m for r in res_bad_val for m in r.msgs)


@pytest.mark.parametrize("prefix", ["", "/", "./"])
@pytest.mark.parametrize("coefficient_name", ["ap", "ap-1.0"])
def test_formula_references_agree_across_checks(hybrid_bounds, prefix, coefficient_name):
    ds = hybrid_bounds
    if coefficient_name != "ap":
        ds.renameVariable("ap", coefficient_name)
        ds.renameVariable("ap_bnds", coefficient_name + "_bnds")
    ds["lev"].computed_standard_name = "air_pressure"
    ds["lev"].formula_terms = f"ap: {prefix}{coefficient_name} b: {prefix}b ps: ps"
    ds["lev_bnds"].formula_terms = f"ap: {prefix}{coefficient_name}_bnds b: {prefix}b_bnds ps: /ps"
    checker = CF1_11Check()
    checker.setup(ds)
    for method in (checker.check_cell_boundaries, checker.check_dimensionless_vertical_coordinates):
        assert not [m for r in method(ds) for m in r.msgs]
    expected = {coefficient_name + "_bnds", "b_bnds"}
    assert util._get_formula_boundary_variables(ds) == expected
    assert checker._get_formula_terms_bounds_variables(ds, {"lev_bnds"}) == expected
    for name in expected:
        assert not util.is_geophysical(ds, name)


def test_formula_resolution_uses_referring_group_and_ancestors(hybrid_bounds):
    ds = hybrid_bounds
    child = ds.createGroup("model")
    grandchild = child.createGroup("levels")
    local_ap = child.createVariable("ap", "f8", ("lev",))
    local_bounds = child.createVariable("ap_bnds", "f8", ("lev", "nv"))
    lev = grandchild.createVariable("z", "f8", ("lev",))
    bounds = grandchild.createVariable("z_bnds", "f8", ("lev", "nv"))
    lev.formula_terms = "ap: ap b: /b ps: /ps"
    bounds.formula_terms = "ap: ../ap_bnds b: /b_bnds ps: /ps"
    assert util._resolve_formula_variable(grandchild, "ap") is local_ap
    assert util._resolve_formula_variable(grandchild, "../ap_bnds") is local_bounds
    assert util._resolve_formula_variable(grandchild, "/ap") is ds["ap"]
    assert util._resolve_formula_variable(grandchild, "ps") is ds["ps"]
    assert util._resolve_formula_variable(grandchild, "missing/ap") is None
    assert util._resolve_formula_variable(ds, "../ap") is None
    assert not CF1_11Check._check_bounds_formula_terms(ds, lev, bounds)
    # A same-named scalar at the root must not replace the local coefficient.
    ds.renameVariable("ap", "root_ap")
    ds.createVariable("ap", "f8")
    assert not CF1_11Check._check_bounds_formula_terms(ds, lev, bounds)


@pytest.mark.parametrize("formula", ["ap: ap ap: ap b: b ps: ps", "ap: ap b: b ps: /missing", "ap: ap b: b junk", 123])
def test_coordinate_formula_invalid_references_still_fail(hybrid_bounds, formula):
    hybrid_bounds["lev"].formula_terms = formula
    checker = CF1_11Check()
    checker.setup(hybrid_bounds)
    assert any(r.msgs for r in checker.check_dimensionless_vertical_coordinates(hybrid_bounds))


def test_formula_checks_support_mock_variables_without_group(hybrid_bounds):
    hybrid_bounds["lev"].computed_standard_name = "air_pressure"
    mlev = MockVariable(hybrid_bounds.variables["lev"])
    mlb = MockVariable(hybrid_bounds.variables["lev_bnds"])
    hybrid_bounds.variables["lev"] = mlev
    assert not CF1_11Check._check_bounds_formula_terms(hybrid_bounds, mlev, mlb)
    assert util._get_formula_boundary_variables(hybrid_bounds) == {"ap_bnds", "b_bnds"}
    checker = CF1_7Check()
    checker.setup(hybrid_bounds)
    assert not [m for r in checker.check_dimensionless_vertical_coordinates(hybrid_bounds) for m in r.msgs]


def test_malformed_formula_paths_return_none_and_fail_checks(hybrid_bounds):
    group = hybrid_bounds.createGroup("g")
    group.createVariable("sub", "f8", ("lev",))
    for bad in ("//ap", "/ap/", "ap/", "g//sub", "/g//sub", "g/sub/", "/", "./", ".", "..", "g/.."):
        assert util._resolve_formula_variable(hybrid_bounds, bad) is None
    for bad in ("//ap", "/ap/", "ap/", "sub/"):
        hybrid_bounds["lev"].computed_standard_name = "air_pressure"
        hybrid_bounds["lev"].formula_terms = f"ap: {bad} b: b ps: ps"
        checker = CF1_11Check()
        checker.setup(hybrid_bounds)
        assert any(r.msgs for r in checker.check_dimensionless_vertical_coordinates(hybrid_bounds))
        assert checker._check_bounds_formula_terms(hybrid_bounds, hybrid_bounds["lev"], hybrid_bounds["lev_bnds"])


@pytest.mark.parametrize("bounds_ref", ["/lev_bnds", "./lev_bnds", " lev_bnds ", "sub/lev_bnds"])
def test_path_qualified_bounds_agree_across_checks(tmp_path, bounds_ref):
    with Dataset(tmp_path / "path_bounds.nc", "w") as ds:
        ds.createDimension("lev", 2)
        ds.createDimension("nv", 2)
        lev = ds.createVariable("lev", "f8", ("lev",))
        lev.standard_name = "atmosphere_hybrid_sigma_pressure_coordinate"
        lev.units = "1"
        lev.positive = "down"
        lev.bounds = bounds_ref
        lev.formula_terms = "ap: ap b: b ps: ps"
        if bounds_ref == "sub/lev_bnds":
            sub = ds.createGroup("sub")
            lb = sub.createVariable("lev_bnds", "f8", ("lev", "nv"))
        else:
            lb = ds.createVariable("lev_bnds", "f8", ("lev", "nv"))
        lb.formula_terms = "ap: ap_bnds b: b_bnds ps: ps"
        for name in ("ap", "b"):
            ds.createVariable(name, "f8", ("lev",))
            ds.createVariable(name + "_bnds", "f8", ("lev", "nv"))
        ds.createVariable("ps", "f8")

        checker = CF1_11Check()
        checker.setup(ds)
        any_bnds = util.get_cell_boundary_variables(ds)
        if bounds_ref != "sub/lev_bnds":
            assert any_bnds == ["lev_bnds"]
            assert util.get_cell_boundary_map(ds) == {"lev": "lev_bnds"}
            assert not [m for r in checker.check_cell_boundaries(ds) for m in r.msgs]
        assert util._get_formula_boundary_variables(ds) == {"ap_bnds", "b_bnds"}
        assert checker._get_formula_terms_bounds_variables(ds, set(any_bnds)) == {"ap_bnds", "b_bnds"}
        assert util.is_geophysical(ds, "ap_bnds") is False
        assert util.is_geophysical(ds, "b_bnds") is False
