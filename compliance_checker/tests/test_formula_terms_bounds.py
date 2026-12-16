"""Regression cases for parametric coordinate bounds, CF 1.7 section 7.1."""

import numpy as np
import pytest
from netCDF4 import Dataset

from compliance_checker.cf.cf_1_6 import CF1_6Check
from compliance_checker.cf.cf_1_7 import CF1_7Check
from compliance_checker.cf.cf_1_11 import CF1_11Check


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
