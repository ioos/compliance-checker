import copy
import json
import os
import re
import sqlite3
from itertools import chain

import numpy as np
import pytest
import requests_mock
from netCDF4 import Dataset, stringtoarr

import compliance_checker.cf.util as cfutil
from compliance_checker.cf import (
    CF1_6Check,
    CF1_7Check,
    CF1_8Check,
    CF1_9Check,
    CF1_11Check,
    CF1_12Check,
    dimless_vertical_coordinates_1_6,
    dimless_vertical_coordinates_1_7,
)
from compliance_checker.cf.appendix_d import no_missing_terms
from compliance_checker.cf.util import (
    StandardNameTable,
    create_cached_data_dir,
    download_cf_standard_name_table,
    is_time_variable,
    is_vertical_coordinate,
    units_temporal,
)
from compliance_checker.suite import CheckSuite
from compliance_checker.tests import BaseTestCase
from compliance_checker.tests.helpers import (
    MockNetCDF,
    MockRaggedArrayRepr,
    MockTimeSeries,
    MockVariable,
)
from compliance_checker.tests.resources import STATIC_FILES


def get_results(results):
    """
    Returns a tuple of the value scored, possible, and a list of messages
    in the result set.
    """
    out_of = 0
    scored = 0
    if isinstance(results, dict):
        results_list = results.values()
    else:
        results_list = results
    for r in results_list:
        if isinstance(r.value, tuple):
            out_of += r.value[1]
            scored += r.value[0]
        else:
            out_of += 1
            scored += int(r.value)

    # Store the messages
    messages = []
    for r in results_list:
        messages.extend(r.msgs)

    return scored, out_of, messages


class TestCF1_6(BaseTestCase):
    def setup_method(self):
        """Initialize a CF1_6Check object."""

        self.cf = CF1_6Check()

    def test_extension(self):
        # TEST CONFORMANCE 2.1
        ds = MockTimeSeries()
        result = self.cf.check_filename(ds)
        assert result.value[0] == result.value[1]
        ds = MockTimeSeries("filename.notncending")
        result = self.cf.check_filename(ds)
        assert result.value[0] != result.value[1]

    def test_coord_data_vars(self):
        """Check that coordinate data variables are properly handled"""

        ds = MockTimeSeries()
        ds.createDimension("siglev", 20)

        temp = ds.createVariable(
            "temp",
            np.float64,
            dimensions=("time",),
            fill_value=99999999999999999999.0,
        )
        temp.coordinates = "sigma noexist"
        ds.createVariable("sigma", np.float64, dimensions=("siglev",))

        self.cf.setup(ds)

        # time is a NUG coordinate variable, sigma is not, but is referred to in
        # variables, so both should show up in cf_coord_data_vars.
        # noexist does not exist in the dataset's variables, so it is not
        # present in coord_data_vars
        assert self.cf.coord_data_vars == {"time", "sigma"}

        ds = MockTimeSeries()
        ds.variables["time"][:3] = np.array([20, -2, 0])

        # Section 1.2 Terminology:
        # Coordinate Variable
        # We use this term precisely as it is defined in the NUG section on coordinate variables.
        # It is a one-dimensional variable with the same name as its dimension [e.g., time(time)],
        # and it is defined as a numeric data type with values that are ordered monotonically.
        # Missing values are not allowed in coordinate variables.
        result = self.cf.check_coordinate_variables_strict_monotonicity(ds)
        _, _, messages = get_results(result)

        assert 'Coordinate variable "time" must be strictly monotonic' in messages

    def test_check_coordinate_variables_strict_monotonicity_string_var(self):
        # a 1D NC_STRING variable named after its dimension should not crash
        # monotonicity check
        ds = MockTimeSeries()
        ds.createDimension("x", 2)
        x = ds.createVariable("x", str, ("x",))
        x[0] = "a"
        x[1] = "b"

        result = self.cf.check_coordinate_variables_strict_monotonicity(ds)
        _, _, messages = get_results(result)
        assert not any('"x"' in msg for msg in messages)

    # --------------------------------------------------------------------------------
    # Compliance Tests
    # --------------------------------------------------------------------------------

    def test_check_data_types(self):
        """
        Invoke check_data_types() and loop through all variables to check data
        types. Pertains to 2.2. The netCDF data types char, byte, short, int,
        float or real, and double are all acceptable. NetCDF4 allows string as
        data type, which is also acceptable.
        """

        # TEST CONFORMANCE 2.2 REQUIRED
        # TODO: Check 1D char array

        # check default netCDF data types
        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        result = self.cf.check_data_types(dataset)
        assert result.value[0] == result.value[1]

        # check if variables of type `string` is properly processed
        dataset = self.load_dataset(STATIC_FILES["string"])
        if dataset.file_format != "NETCDF4":
            raise RuntimeError(
                "netCDF file of wrong format (not netCDF4) was created for checking",
            )
        result = self.cf.check_data_types(dataset)
        assert result.value[0] == result.value[1]

        # check bad data types
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_data_types(dataset)

        # TODO
        # the acdd_reformat_rebase branch has a new .nc file
        # which constructs the temp variable with an int64 dtype --
        # upon rebasing, this should work as expected
        # assert result.msgs[0] == u'The variable temp failed because the datatype is int64'
        # assert result.value == (6, 7)

    def test_check_child_attr_data_types(self):
        """
        Tests check_child_attr_data_types() to ensure the attributes specified in Section 2.5.1
        have a matching data type to their parent variables."""

        # create dataset using MockDataset (default constructor gives it time dimension)
        ds = MockTimeSeries()
        ds.createVariable(
            "temp",
            np.float64,
            dimensions=("time"),
        )  # add variable "temp" with dimension "time"

        # check where no special data attrs are present, should result good
        result = self.cf.check_child_attr_data_types(
            ds,
        )  # checks all special attrs for all variables
        self.assert_result_is_good(result)

        # delete the dataset and start over to create the variable with _FillValue at time of creation
        del ds
        ds = MockTimeSeries()
        ds.createVariable(
            "temp",
            np.float64,
            dimensions=("time",),
            fill_value=99999999999999999999.0,
        )

        # give temp _FillValue as a float, expect good result
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_good(result)

        # give temp valid_range as an array of floats, all should check out
        ds.variables["temp"].setncattr("valid_range", np.array([35.0, 38.0]))
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_good(result)

        # dimensions would probably not be time for platform,
        # but this makes for an easy sanity check against string-like
        # variables and attributes
        var = ds.createVariable("platform", "S1", dimensions=("time",), fill_value="")

        # this probably doesn't make much sense -- more for _FillValue,
        # but _FillVaue data type checks are done at variable creation time?
        # Can't set manually
        var.setncattr("valid_max", -999)
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_bad(result)
        # str or bytes should work
        var.setncattr("valid_max", "@")
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_good(result)
        var.setncattr("valid_max", b"@")
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_good(result)

        # now give invalid integer for valid_min; above two should still check
        # out, this one should fail
        ds.variables["temp"].setncattr("valid_min", 45)
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_bad(result)

        # now give invalid string for valid_max
        ds.variables["temp"].setncattr("valid_max", "eighty")
        result = self.cf.check_child_attr_data_types(ds)
        self.assert_result_is_bad(result)

        # TODO for CF-1.7: actual_range, actual_min/max

    def test_appendix_a(self):
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        # Ordinarily, options would be specified in the checker constructor, but
        # we set them manually here so we don't have to monkey patch `setUp`
        self.cf.options = {"enable_appendix_a_checks": None}
        new_check = copy.deepcopy(self.cf)
        self.cf.setup(dataset)
        aa_results = self.cf.check_appendix_a(dataset)
        flat_messages = {msg for res in aa_results for msg in res.msgs}
        assert '[Appendix A] Attribute "compress" should not be present in non-coordinate data (D) variable "temp". This attribute may only appear in coordinate data (C).' in flat_messages
        assert "add_offset must be a numeric type" in flat_messages
        nc_obj = MockTimeSeries()
        nc_obj._FillValue = "-9999.00"
        new_check.setup(nc_obj)
        res2 = new_check.check_appendix_a(nc_obj)
        flat_messages = {msg for res in res2 for msg in res.msgs}
        assert '[Appendix A] Attribute "_FillValue" should not be present in global (G) attributes. This attribute may only appear in coordinate data (C) and non-coordinate data (D).' in flat_messages

    def test_naming_conventions(self):
        """
        Section 2.3 Naming Conventions

        Variable, dimension and attr names should begin with a letter and be composed of letters, digits, and underscores.
        """

        # TEST REQD CONFORMANCE 2.3
        # compliant dataset
        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        results = self.cf.check_naming_conventions(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of

        # non-compliant dataset
        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_naming_conventions(dataset)
        scored, out_of, messages = get_results(results)
        assert len(results) == 3
        assert scored < out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 2
        assert all(r.name == "§2.3 Naming Conventions" for r in results)

        # another non-compliant dataset
        dataset = self.load_dataset(STATIC_FILES["chap2"])
        results = self.cf.check_naming_conventions(dataset)
        scored, out_of, messages = get_results(results)
        assert len(results) == 3
        assert scored < out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 2
        assert all(r.name == "§2.3 Naming Conventions" for r in results)

        dataset = MockTimeSeries()
        # test for ignored attributes
        temp = dataset.createVariable("temperature", "f8", ("time",), fill_value=-9999)
        temp.standard_name = "sea_water_temperature"
        temp.units = "degrees_C"
        temp.DODS = ""
        temp._ChunkSizes = 5
        temp._Coordinate = ""
        temp._Unsigned = 0
        temp._Encoding = "utf-8"
        results = self.cf.check_naming_conventions(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of

    def test_check_names_unique(self):
        """
        2.3 names should not be distinguished purely by case, i.e., if case is disregarded, no two names should be the same.
        """
        # TEST CONFORMANCE 2.3 Recommended
        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        result = self.cf.check_names_unique(dataset)

        num_var = len(dataset.variables)
        expected = (num_var,) * 2

        assert result.value == expected

        dataset = self.load_dataset(STATIC_FILES["chap2"])
        result = self.cf.check_names_unique(dataset)
        assert result.value == (6, 7)
        assert result.msgs[0] == "Variables are not case sensitive. Duplicate variables named: not_unique"

    def test_check_dimension_names(self):
        """
        2.4 A variable may have any number of dimensions, including zero, and the dimensions must all have different names.
        """

        # TEST CONFORMANCE 2.4 REQUIRED

        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_dimension_names(dataset)
        assert result.value == (6, 7)

        dataset = self.load_dataset(STATIC_FILES["chap2"])
        result = self.cf.check_dimension_names(dataset)
        assert result.msgs[0] == "no_reason has two or more dimensions named time"

    def test_check_dimension_order(self):
        """
        2.4 If any or all of the dimensions of a variable have the interpretations of "date or time" (T), "height or depth" (Z),
        "latitude" (Y), or "longitude" (X) then we recommend, those dimensions to appear in the relative order T, then Z, then Y,
        then X in the CDL definition corresponding to the file. All other dimensions should, whenever possible, be placed to the
        left of the spatiotemporal dimensions.
        """
        # TEST CONFORMANCE 2.4 RECOMMENDED
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_dimension_order(dataset)
        assert result.value == (5, 6)
        assert result.msgs[0] == (
            "really_bad's spatio-temporal dimensions are not in the "
            "recommended order T, Z, Y, X and/or further dimensions are not "
            "located left of T, Z, Y, X. The dimensions (and their guessed "
            "types) are latitude (Y), power (U) (with U: other/unknown; L: "
            "unlimited)."
        )

        dataset = self.load_dataset(STATIC_FILES["dimension_order"])
        result = self.cf.check_dimension_order(dataset)
        assert (3, 3) == result.value
        assert [] == result.msgs

    @staticmethod
    def _hybrid_sigma_dataset(ps_dims=("time", "lat", "lon")):
        """Minimal parametric vertical coordinate with CF §4.3.3 bounds."""
        ds = MockNetCDF()
        ds.createDimension("time", 1)
        ds.createDimension("lev", 2)
        ds.createDimension("lat", 2)
        ds.createDimension("lon", 2)
        ds.createDimension("bnds", 2)

        time = ds.createVariable("time", "d", ("time",))
        time.standard_name = "time"
        time.units = "days since 2000-01-01"
        time.axis = "T"
        lat = ds.createVariable("lat", "d", ("lat",))
        lat.standard_name = "latitude"
        lat.units = "degrees_north"
        lat.axis = "Y"
        lon = ds.createVariable("lon", "d", ("lon",))
        lon.standard_name = "longitude"
        lon.units = "degrees_east"
        lon.axis = "X"

        lev = ds.createVariable("lev", "d", ("lev",))
        lev.standard_name = "atmosphere_hybrid_sigma_pressure_coordinate"
        lev.units = "1"
        lev.axis = "Z"
        lev.positive = "down"
        lev.formula_terms = "ap: ap b: b ps: ps"
        lev.bounds = "lev_bnds"

        lev_bnds = ds.createVariable("lev_bnds", "d", ("lev", "bnds"))
        # The vertical-dependent terms name different variables here; ps does
        # not depend on the vertical dimension and keeps its name.
        lev_bnds.formula_terms = "ap: ap_bnds b: b_bnds ps: ps"

        ds.createVariable("ap", "d", ("lev",))
        ds.createVariable("b", "d", ("lev",))
        ds.createVariable("ap_bnds", "d", ("lev", "bnds"))
        ds.createVariable("b_bnds", "d", ("lev", "bnds"))

        ps = ds.createVariable("ps", "f", ps_dims)
        ps.standard_name = "surface_air_pressure"
        ps.units = "Pa"
        ta = ds.createVariable("ta", "f", ("time", "lev", "lat", "lon"))
        ta.standard_name = "air_temperature"
        ta.units = "K"
        return ds

    def test_check_dimension_order_formula_terms_bounds(self):
        """
        CF §4.3.3: the boundary variable of a parametric vertical coordinate
        carries its own formula_terms naming the bounds of each vertical-
        dependent term (ap_bnds, b_bnds). Those are bounds variables and must
        not be subject to the §2.4 dimension order recommendation, even though
        they are named by formula_terms rather than by a bounds attribute.
        """
        dataset = self._hybrid_sigma_dataset()
        result = self.cf.check_dimension_order(dataset)
        assert [] == result.msgs
        assert result.value[0] == result.value[1]

    def test_check_dimension_order_formula_terms_shared_variable(self):
        """
        Terms that do not depend on the vertical dimension keep the same name
        in both formula_terms attributes (ps). Those are ordinary variables and
        must still be checked, otherwise the exclusion hides real findings.
        """
        dataset = self._hybrid_sigma_dataset(ps_dims=("lat", "time", "lon"))
        result = self.cf.check_dimension_order(dataset)
        assert any(msg.startswith("ps's") for msg in result.msgs)
        assert not any(msg.startswith(("ap_bnds's", "b_bnds's")) for msg in result.msgs)

    def test_check_fill_value_equal_missing_value(self):
        """
        According to CF §2.5.1 Recommendations: If both missing_value and _FillValue be used,
        they should have the same value.
        """
        # TEST CONFORMANCE 2.5.1 RECOMMENDED
        dataset = MockTimeSeries()
        # Case of _FillValue and missing_value are not equal
        dataset.createVariable("a", "d", ("time",), fill_value=9999.9)
        dataset.variables["a"][0] = 1
        dataset.variables["a"][1] = 2
        dataset.variables["a"].setncattr("missing_value", [9939.9])

        # Case of _FillValue and missing_value are equal
        dataset.createVariable("b", "d", ("time",), fill_value=9999.9)
        dataset.variables["b"][0] = 1
        dataset.variables["b"][1] = 2
        dataset.variables["b"].setncattr("missing_value", [9999.9])

        # Case of _FillValue and missing_value are equal but set to NaN
        dataset.createVariable("c", "d", ("time",), fill_value=float("nan"))
        dataset.variables["c"][0] = 1
        dataset.variables["c"][1] = 2
        dataset.variables["c"].setncattr("missing_value", [float("nan")])

        result = self.cf.check_fill_value_equal_missing_value(dataset)

        # check if the test fails when when variable "a" is checked.
        expected_msgs = [f"For the variable {v_name} the missing_value must be equal to the _FillValue" for v_name in ("a")]

        assert result.msgs == expected_msgs

    def test_check_valid_range_and_valid_min_max_present(self):
        """
        2.5.1 Missing data, valid and actual range of data
        Requirements:
        The valid_range attribute must not be present if the
        valid_min and/or valid_max attributes are present.
        """
        # TEST CONFORMANCE 2.5.1 REQUIRED
        dataset = MockTimeSeries()
        # Case of valid_min, valid_max, and valid_range are present
        dataset.createVariable("a", "d", ("time",), fill_value=9999.9)
        dataset.variables["a"][0] = 1
        dataset.variables["a"][1] = 2
        dataset.variables["a"].setncattr("valid_min", [-10])
        dataset.variables["a"].setncattr("valid_max", [10])
        dataset.variables["a"].setncattr("valid_range", [-10, 10])

        # Case of valid_min and valid_max are present and valid_range is absent
        dataset.createVariable("b", "d", ("time",), fill_value=9999.9)
        dataset.variables["b"][0] = 1
        dataset.variables["b"][1] = 2
        dataset.variables["a"].setncattr("valid_min", [-10])
        dataset.variables["a"].setncattr("valid_max", [10])

        # Case of valid_min and valid_max are absent and valid_range is present
        dataset.createVariable("c", "d", ("time",), fill_value=9999.9)
        dataset.variables["c"][0] = 1
        dataset.variables["c"][1] = 2
        dataset.variables["c"].setncattr("valid_range", [-10, 10])

        result = self.cf.check_valid_range_and_valid_min_max_present(dataset)

        # check if the test fails when when variable "a" is checked.
        expected_msgs = [f"For the variable {v_name} the valid_range attribute must not be present if the valid_min and/or valid_max attributes are present" for v_name in ("a")]

        assert result.msgs == expected_msgs
        assert result.value[0] < result.value[1]

    def test_check_fill_value_outside_valid_range(self):
        """
        2.5.1 The _FillValue should be outside the range specified by valid_range (if used) for a variable.
        """
        # TEST CONFORMANCE 2.5.1 REQUIRED
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_fill_value_outside_valid_range(dataset)
        assert result.msgs[0] == ("salinity:_FillValue (1.0) should be outside the range specified by valid_min/valid_max (-10, 10)")

        dataset = self.load_dataset(STATIC_FILES["chap2"])
        result = self.cf.check_fill_value_outside_valid_range(dataset)
        assert result.value == (1, 2)
        assert result.msgs[0] == ("wind_speed:_FillValue (12.0) should be outside the range specified by valid_min/valid_max (0.0, 20.0)")

    def test_check_conventions_are_cf_16(self):
        """
        §2.6.1 the NUG defined global attribute Conventions to the string value
        "CF-1.6"
        """
        # TEST CONFORMANCE 2.6.1 REQUIRED
        # Note: conformance doc for 1.6 mentions CF-1.5
        # :Conventions = "CF-1.6"
        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        result = self.cf.check_conventions_version(dataset)
        assert result.value

        # :Conventions = "CF-1.6 ,ACDD" ;
        dataset = self.load_dataset(STATIC_FILES["conv_multi"])
        result = self.cf.check_conventions_version(dataset)
        assert result.value

        # :Conventions = "NoConvention"
        dataset = self.load_dataset(STATIC_FILES["conv_bad"])
        result = self.cf.check_conventions_version(dataset)
        assert not result.value
        assert result.msgs[0] == ('§2.6.1 Conventions global attribute does not contain "CF-1.6"')

    def test_check_convention_globals(self):
        """
        Load up a dataset and ensure title and history global attrs are checked
        properly (§2.6.2).
        """

        # CONFORMANCE 2.6.2
        # check for pass
        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        result = self.cf.check_convention_globals(dataset)
        assert result.value[0] == result.value[1]

        # check if it doesn't exist that we pass
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_convention_globals(dataset)
        assert result.value[0] != result.value[1]
        assert result.msgs[0] == "§2.6.2 global attribute title should exist and be a non-empty string"

    def test_check_convention_possibly_var_attrs(self):
        """
        §2.6.2 The units attribute is required for all variables that represent dimensional quantities
        (except for boundary variables defined in Section 7.1, "Cell Boundaries" and climatology variables
        defined in Section 7.4, "Climatological Statistics").

        Units are not required for dimensionless quantities. A variable with no units attribute is assumed
        to be dimensionless. However, a units attribute specifying a dimensionless unit may optionally be
        included.

        - units required
        - type must be recognized by udunits
        - if std name specified, must be consistent with standard name table, must also be consistent with a
          specified cell_methods attribute if present
        """

        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        result = self.cf.check_convention_possibly_var_attrs(dataset)
        # 10x comment attrs
        # 1x institution
        # 1x source
        # 1x EMPTY references
        assert result.value[0] != result.value[1]
        assert result.msgs[0] == "§2.6.2 references global attribute should be a non-empty string"

        # load bad_data_type.nc
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        result = self.cf.check_convention_possibly_var_attrs(dataset)
        # no references
        # institution is a 10L
        # no source

        # comments don't matter unless they're empty

        assert result.value[0] != result.value[1]
        assert result.msgs[0] == "§2.6.2 salinity:institution should be a non-empty string"

    def test_check_standard_name(self):
        """
        3.3 A standard name is associated with a variable via the attribute standard_name which takes a
        string value comprised of a standard name optionally followed by one or more blanks and a
        standard name modifier
        """
        dataset = self.load_dataset(STATIC_FILES["2dim"])
        results = self.cf.check_standard_name(dataset)
        for each in results:
            assert each.value

        # load failing ds
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        results = self.cf.check_standard_name(dataset)
        score, out_of, messages = get_results(results)

        # 9 vars checked, 8 fail
        assert len(results) == 9
        assert score < out_of
        assert all(r.name == "§3.3 Standard Name" for r in results)

        # check recommendations with a misspelled standard name
        dataset = MockTimeSeries()
        temperature = dataset.createVariable("temperature", "f8", ("time",))
        temperature.units = "degree_C"
        temperature.standard_name = "sea_water_temperatrue"
        results = self.cf.check_standard_name(dataset)
        score, out_of, messages = get_results(results)
        # only check for recommendation substring as recommendations might
        # vary with differing standard name tables
        assert " Possible close match(es):" in messages[-1]

        # load different ds --  ll vars pass this check
        dataset = self.load_dataset(STATIC_FILES["reduced_horizontal_grid"])
        results = self.cf.check_standard_name(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of

        dataset = MockTimeSeries()
        temperature = dataset.createVariable("temperature", "f8", ("time",))
        temperature.standard_name = "sea_water_temperature"
        temperature.ancillary_variables = "temperature_flag"

        temperature_flag = dataset.createVariable("temperature_flag", "i2", ("time",))
        # bad modifier
        temperature_flag.standard_name = "sea_water_temperature status flag"
        _, _, messages = get_results(self.cf.check_standard_name(dataset))
        assert 'Standard name modifier "status flag" for variable temperature_flag is not a valid modifier according to CF Appendix C' in messages
        # proper name, units supplied
        temperature_flag.standard_name = "sea_water_temperature status_flag"
        temperature_flag.units = "1"
        _, _, messages = get_results(self.cf.check_standard_name(dataset))

        # TEST CONFORMANCE 3 RECOMMENDED
        # long_name or standard_name present
        del temperature.standard_name
        _, _, messages = get_results(self.cf.check_standard_name(dataset))
        assert "Attribute long_name or/and standard_name is highly recommended for variable temperature" in messages

    def test_cell_bounds(self):
        dataset = self.load_dataset(STATIC_FILES["grid-boundaries"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (2, 2)

        dataset = self.load_dataset(STATIC_FILES["cf_example_cell_measures"])
        results = self.cf.check_cell_boundaries(dataset)

        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        results = self.cf.check_cell_boundaries(dataset)

        dataset = self.load_dataset(STATIC_FILES["bounds_bad_order"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        # Make sure that the rgrid coordinate variable isn't checked for standard_name
        assert (score, out_of) == (0, 2)

        dataset = self.load_dataset(STATIC_FILES["bounds_bad_num_coords"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 2)

        dataset = self.load_dataset(STATIC_FILES["1d_bound_bad"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 2)

    def test_cell_measures(self):
        dataset = self.load_dataset(STATIC_FILES["cell_measure"])
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of
        assert score > 0

        dataset = self.load_dataset(STATIC_FILES["bad_cell_measure1"])
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        expected_message = (
            "The cell_measures attribute for variable PS is formatted incorrectly. "
            "It should take the form of 'area: cell_var', 'volume: cell_var', or "
            "multiple such pairs separated by spaces (e.g. 'area: a volume: v'), "
            "where each cell_var is an existing variable describing the cell measures."
        )
        assert expected_message in messages

        dataset = self.load_dataset(STATIC_FILES["bad_cell_measure2"])
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        message = "Cell measure variable box_area referred to by PS is not present in dataset variables"
        assert message in messages

        dataset = MockTimeSeries()
        dataset.createVariable("PS", "d", ("time",))  # dtype=double, dims=time
        dataset.variables["PS"].setncattr("cell_measures", "area: cell_area")
        # ensure the cell_measures var is in the dataset
        dataset.createVariable("cell_area", "d", ("time",))
        dataset.variables["cell_area"].setncattr("units", "m3")
        # TEST CONFORMANCE 7.2 REQUIRED
        # inappropriate length exponent for area
        expected_fail_msg = (
            'Variable "cell_area" must have units which are convertible to UDUNITS "m2" when variable is referred to by a dataset variable with cell_methods attribute with a measure type of "area".'
        )
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        assert expected_fail_msg in messages

        # set erroneous units that aren't convertible to UDUnits length
        # units
        dataset.variables["cell_area"].setncattr("units", "s3")
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        assert expected_fail_msg in messages

        # TEST CONFORMANCE 7.2 REQUIRED 1/2
        dataset.createDimension("depth2", 5)
        dataset.variables["PS"].setncattr("cell_measures", "area: cell_area2")
        dataset.createVariable("cell_area2", "f8", ("time", "depth2"))
        dataset.variables["cell_area2"].setncattr("units", "m2")
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        assert "Cell measure variable cell_area2 must have dimensions which are a subset of those defined in variable PS." in messages

        # CF §7.2 allows a list of "measure: name" pairs, so a variable may
        # carry more than one entry. Both should validate.
        dataset_multi = MockTimeSeries()
        dataset_multi.createVariable("PS", "d", ("time",))
        dataset_multi.variables["PS"].setncattr(
            "cell_measures",
            "area: area_var volume: volume_var",
        )
        for name, units in (("area_var", "m2"), ("volume_var", "m3")):
            v = dataset_multi.createVariable(name, "d", ("time",))
            v.setncattr("units", units)
        results = self.cf.check_cell_measures(dataset_multi)
        score, out_of, messages = get_results(results)
        assert score == out_of and score > 0, f"multi-measure case should pass but got messages: {messages}"

        # Two entries of the same measure type would have to disagree, so a
        # second 'area:' is rejected. See the note in cf_1_6.py.
        dataset_multi.variables["PS"].setncattr(
            "cell_measures",
            "area: area_var area: area_var",
        )
        results = self.cf.check_cell_measures(dataset_multi)
        score, out_of, messages = get_results(results)
        assert any("more than one 'area' entry" in m for m in messages), f"duplicate measure type should fail but messages were: {messages}"

    def test_climatology_cell_methods(self):
        """
        Checks that climatology cell_methods strings are properly validated
        """
        dataset = self.load_dataset(STATIC_FILES["climatology"])
        results = self.cf.check_climatological_statistics(dataset)
        # cell methods in this file is
        # "time: mean within days time: mean over days"
        score, out_of, messages = get_results(results)
        assert score == out_of
        temp_var = dataset.variables["temperature"] = MockVariable(
            dataset.variables["temperature"],
        )
        temp_var.cell_methods = "INVALID"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score != out_of
        # incorrect time units
        temp_var.cell_methods = "time: mean within years time: mean over days"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score != out_of
        # can only have third method over years if first two are within and
        # over days, respectively
        temp_var.cell_methods = "time: mean within years time: mean over years time: sum over years"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score != out_of
        # this, on the other hand, should work.
        temp_var.cell_methods = "time: mean within days time: mean over days time: sum over years"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of
        # parenthesized comment to describe climatology
        temp_var.cell_methods = "time: sum within days time: maximum over days (ENSO years)"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of
        # two time expression
        temp_var.cell_methods = "time: mean within years time: mean over years"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of

        # TEST CONFORMANCE 7.4 REQUIRED 5/6
        dataset.variables["climatology_bounds"] = MockVariable(
            dataset.variables["climatology_bounds"],
        )
        clim_bounds = dataset.variables["climatology_bounds"]
        clim_bounds.standard_name = "forecast_reference_time"
        clim_bounds.calendar = "proleptic_gregorian"
        clim_bounds.units = "hours since 1999-02-01"
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        for attr_name in ("calendar", "standard_name", "units"):
            assert f"Attribute {attr_name} must have the same value in both variables {clim_bounds.name} and time" in messages
        # TEST CONFORMANCE 7.4 REQUIRED 6/6
        clim_bounds.missing_value = clim_bounds._FillValue = -9999.99
        results = self.cf.check_climatological_statistics(dataset)
        score, out_of, messages = get_results(results)
        assert f"Climatology variable {clim_bounds.name} may not contain attributes _FillValue or missing_value" in messages

        # TEST CONFORMANCE 7.4 REQUIRED 3/6
        bad_dim_ds = MockTimeSeries()
        bad_dim_ds.createDimension("clim_bounds", 3)

        temp = bad_dim_ds.createVariable("temperature", "f8", ("time",))
        bad_dim_ds.createVariable("clim_bounds", "f8", ("time"))
        temp.climatology = "clim_bounds"
        results = self.cf.check_climatological_statistics(bad_dim_ds)
        assert results[1].value[0] < results[1].value[1]
        assert results[1].msgs[0] == 'Climatology dimension "clim_bounds" should only contain two elements'
        # TEST CONFORMANCE 7.4 REQUIRED 1/6
        assert results[0].msgs[0] == "Variable temperature is not detected as a time coordinate variable, but has climatology attribute"

        # TEST CONFORMANCE 7.4 REQUIRED 2/6
        bad_dim_ds.variables["time"].climatology = 1
        results = self.cf.check_climatological_statistics(bad_dim_ds)
        assert results[0].msgs[0] == "Variable time must have a climatology attribute which is a string"

    def test_check_ancillary_variables(self):
        """
        Test to ensure that ancillary variables are properly checked
        """

        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        results = self.cf.check_ancillary_variables(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§3.4 Ancillary Data"]
        assert result.value == (2, 2)

        dataset = self.load_dataset(STATIC_FILES["bad_reference"])
        results = self.cf.check_ancillary_variables(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§3.4 Ancillary Data"]
        assert result.value == (1, 2)
        assert "temp_qc is not a variable in this dataset" == result.msgs[0]

    def test_download_standard_name_table(self):
        """
        Test that a user can download a specific standard name table
        """
        version = "92"

        data_directory = create_cached_data_dir()
        location = os.path.join(
            data_directory,
            f"cf-standard-name-table-test-{version}.xml",
        )
        download_cf_standard_name_table(version, location)

        # Test that the file now exists in location and is the right version
        assert os.path.isfile(location)
        std_names = StandardNameTable(location)
        assert std_names._version == version
        os.remove(location)

    def test_bad_standard_name_table(self):
        """
        Test that failure in case a bad standard name table is passed.
        """
        # would this ever actually be reached by the code?
        with pytest.raises(IOError):
            StandardNameTable("dummy_non_existent_file.ext")

        nc_obj = MockTimeSeries()
        nc_obj.standard_name_table = "dummy_non_existent_file.ext"
        assert not self.cf._find_cf_standard_name_table(nc_obj)

        nc_obj.standard_name_table = np.array([], np.float64)
        assert not self.cf._find_cf_standard_name_table(nc_obj)

        nc_obj.standard_name_vocabulary = "CF Standard Name Table vNN???"
        with pytest.warns(
            UserWarning,
            match="Cannot extract CF standard name version number from standard_name_vocabulary string",
        ):
            assert not self.cf._find_cf_standard_name_table(nc_obj)

    def test_check_flags(self):
        """Test that the check for flags works as expected."""

        dataset = self.load_dataset(STATIC_FILES["rutgers"])
        results = self.cf.check_flags(dataset)
        scored, out_of, messages = get_results(results)

        # only 4 variables in this dataset do not have perfect scores
        imperfect = [r.value for r in results if r.value[0] < r.value[1]]
        assert len(imperfect) == 4
        dataset.variables["conductivity_qc"] = MockVariable(
            dataset.variables["conductivity_qc"],
        )
        # Test with single element.  Will fail, but should not throw exception.
        dataset.variables["conductivity_qc"].flag_values = np.array([1], dtype=np.int8)
        results = self.cf.check_flags(dataset)
        # Test with wrong type.  Will fail, but should not throw exception.
        dataset.variables["conductivity_qc"].flag_values = "[1 2]"
        results = self.cf.check_flags(dataset)

    def test_check_flag_masks(self):
        dataset = self.load_dataset(STATIC_FILES["ghrsst"])
        results = self.cf.check_flags(dataset)
        scored, out_of, messages = get_results(results)
        # This is an example of a perfect dataset for flags
        assert scored > 0
        assert scored == out_of

        dataset = MockTimeSeries()
        flags_var = dataset.createVariable("flags", "f8", ("time",))
        flags_var.standard_name = "quality_flag"
        flags_var.flag_meanings = "LAND"
        flags_var.flag_values = [1]
        # test single element
        flags_var.flag_masks = np.array([1], dtype="i2")
        results = self.cf.check_flags(dataset)
        assert scored > 0 and scored == out_of
        # TEST CONFORMANCE 3.5 REQUIRED 7/8
        flags_var.flag_masks = np.array([0, 1], dtype="i2")
        results = self.cf.check_flags(dataset)
        score, out_of, messages = get_results(results)
        assert "flag_masks for variable flags must not contain zero as an element" in messages
        # test wrong type for flag_masks
        flags_var.flag_masks = "[0 1]"
        results = self.cf.check_flags(dataset)
        score, out_of, messages = get_results(results)
        assert "flag_masks (<class 'str'>) must be the same data type as flags (<class 'numpy.float64'>)" in messages
        # IMPLEMENTATION 3.5 REQUIRED 1/1
        flags_var.flag_masks = np.array([1], dtype="i2")
        flags_var.flag_values = np.array([2], dtype="i2")
        results = self.cf.check_flags(dataset)
        score, out_of, messages = get_results(results)
        assert "flag masks and flag values for 'flags' combined don't equal flag values" in messages

    def test_check_bad_units(self):
        """Load a dataset with units that are expected to fail (bad_units.nc).
        There are 6 variables in this dataset, three of which should give
        an error:
            - time, with units "s" (should be <units> since <epoch>)
            - lev, with units "level" (deprecated)"""

        dataset = self.load_dataset(STATIC_FILES["2dim"])
        results = self.cf.check_units(dataset)
        for result in results:
            self.assert_result_is_good(result)

        # Not sure why bad_data_type was being used, we have a dataset specifically for bad units
        # dataset = self.load_dataset(STATIC_FILES['bad_data_type'])

        dataset = self.load_dataset(STATIC_FILES["bad_units"])
        all_results = self.cf.check_units(dataset)

        # use itertools.chain() to unpack the lists of messages
        results_list = list(chain(*(r.msgs for r in all_results if r.msgs)))

        # check the results only have '§3.1 Units' as the header
        assert all(r.name == "§3.1 Units" for r in all_results)

        # check that all the expected variables have been hit
        assert all(any(s in msg for msg in results_list) for s in ["time", "lev"])

    def test_latitude(self):
        """
        Section 4.1 Latitude Coordinate
        """
        # Check compliance
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_latitude(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of

        # Verify non-compliance -- 9/12 pass
        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_latitude(dataset)
        scored, out_of, messages = get_results(results)
        assert scored < out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 3
        assert all(r.name == "§4.1 Latitude Coordinate" for r in results)

        dataset = self.load_dataset(STATIC_FILES["rotated_pole_grid"])
        results = self.cf.check_latitude(dataset)
        scored, out_of, messages = get_results(results)
        assert all(r.name == "§4.1 Latitude Coordinate" for r in results)

        # hack to avoid writing to read-only file
        dataset.variables["rlat"] = MockVariable(dataset.variables["rlat"])
        rlat = dataset.variables["rlat"]
        rlat.name = "rlat"
        # test with a bad value
        rlat.units = "degrees_north"
        results = self.cf.check_latitude(dataset)
        scored, out_of, messages = get_results(results)
        wrong_format = "Grid latitude variable '{}' should use degree equivalent units without east or north components. Current units are {}"
        assert wrong_format.format(rlat.name, rlat.units) in messages
        rlat.units = "radians"
        results = self.cf.check_latitude(dataset)
        scored, out_of, messages = get_results(results)
        assert wrong_format.format(rlat.name, rlat.units) in messages

    def test_longitude(self):
        """
        Section 4.2 Longitude Coordinate
        """
        # Check compliance
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_longitude(dataset)
        score, out_of, messages = get_results(results)
        assert score == out_of

        # Verify non-compliance -- 12 checked, 3 fail
        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_longitude(dataset)
        scored, out_of, messages = get_results(results)
        assert scored < out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 3
        assert all(r.name == "§4.2 Longitude Coordinate" for r in results)

        # check different dataset # TODO can be improved for check_latitude too
        dataset = self.load_dataset(STATIC_FILES["rotated_pole_grid"])
        results = self.cf.check_latitude(dataset)
        scored, out_of, messages = get_results(results)
        # hack to avoid writing to read-only file
        dataset.variables["rlon"] = MockVariable(dataset.variables["rlon"])
        rlon = dataset.variables["rlon"]
        rlon.name = "rlon"
        # test with a bad value
        rlon.units = "degrees_east"
        results = self.cf.check_longitude(dataset)
        scored, out_of, messages = get_results(results)
        wrong_format = "Grid longitude variable '{}' should use degree equivalent units without east or north components. Current units are {}"
        assert wrong_format.format(rlon.name, rlon.units) in messages
        rlon.units = "radians"
        results = self.cf.check_longitude(dataset)
        scored, out_of, messages = get_results(results)
        assert wrong_format.format(rlon.name, rlon.units) in messages

    def test_is_vertical_coordinate(self):
        """
        Section 4.3 Qualifiers for Vertical Coordinate

        NOTE: The standard doesn't explicitly say that vertical coordinates must be a
        coordinate type.
        """
        # Make something that I can attach attrs to
        mock_variable = MockVariable

        # Proper name/standard_name
        known_name = mock_variable()
        known_name.standard_name = "depth"
        assert is_vertical_coordinate("not_known", known_name)

        # Proper Axis
        axis_set = mock_variable()
        axis_set.axis = "Z"
        assert is_vertical_coordinate("not_known", axis_set)

        # Proper units
        units_set = mock_variable()
        units_set.units = "dbar"
        assert is_vertical_coordinate("not_known", units_set)

        # TEST CONFORMANCE 4.3.2
        # Proper units/positive
        positive = mock_variable()
        positive.units = "m"
        positive.positive = "up"
        assert is_vertical_coordinate("not_known", positive)

        # Proper units/negative
        negative = mock_variable()
        negative.units = "m"
        negative.positive = "down"
        assert is_vertical_coordinate("not_known", negative)

        wrong = mock_variable()
        wrong.units = "m"
        wrong.positive = "left"
        assert not is_vertical_coordinate("not_known", wrong)

    def test_vertical_dimension(self):
        """
        Section 4.3.1 Dimensional Vertical Coordinate
        """
        # Check for compliance
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_dimensional_vertical_coordinate(dataset)
        assert len(results) == 2  # New axis/standard_name check added
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        # non-compliance -- one check fails
        dataset = self.load_dataset(STATIC_FILES["illegal-vertical"])
        results = self.cf.check_dimensional_vertical_coordinate(dataset)
        scored, out_of, messages = get_results(results)
        assert len(results) == 2  # New axis/standard_name check added
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)
        assert scored < out_of

    def test_appendix_d(self):
        """
        CF 1.6
        Appendix D
        The definitions given here allow an application to compute dimensional
        coordinate values from the dimensionless ones and associated variables.
        The formulas are expressed for a gridpoint (n,k,j,i) where i and j are
        the horizontal indices, k is the vertical index and n is the time index.
        A coordinate variable is associated with its definition by the value of
        the standard_name attribute. The terms in the definition are associated
        with file variables by the formula_terms attribute. The formula_terms
        attribute takes a string value, the string being comprised of
        blank-separated elements of the form "term: variable", where term is a
        keyword that represents one of the terms in the definition, and variable
        is the name of the variable in a netCDF file that contains the values
        for that term. The order of elements is not significant.
        """

        # For each of the listed dimensionless vertical coordinates,
        # verify that the formula_terms match the provided set of terms
        assert no_missing_terms(
            "atmosphere_ln_pressure_coordinate",
            {"p0", "lev"},
            dimless_vertical_coordinates_1_6,
        )

        assert no_missing_terms(
            "atmosphere_sigma_coordinate",
            {"sigma", "ps", "ptop"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "atmosphere_hybrid_sigma_pressure_coordinate",
            {"a", "b", "ps"},
            dimless_vertical_coordinates_1_6,
        )
        # test alternative terms for
        # 'atmosphere_hybrid_sigma_pressure_coordinate'
        assert no_missing_terms(
            "atmosphere_hybrid_sigma_pressure_coordinate",
            {"ap", "b", "ps"},
            dimless_vertical_coordinates_1_6,
        )
        # check that an invalid set of terms fails
        assert not (
            no_missing_terms(
                "atmosphere_hybrid_sigma_pressure_coordinate",
                {"a", "b", "p"},
                dimless_vertical_coordinates_1_6,
            )
        )
        assert no_missing_terms(
            "atmosphere_hybrid_height_coordinate",
            {"a", "b", "orog"},
            dimless_vertical_coordinates_1_6,
        )
        # missing terms should cause failure
        assert not no_missing_terms(
            "atmosphere_hybrid_height_coordinate",
            {"a", "b"},
            dimless_vertical_coordinates_1_6,
        )
        # excess terms should cause failure
        assert not no_missing_terms(
            "atmosphere_hybrid_height_coordinate",
            {"a", "b", "c", "orog"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "atmosphere_sleve_coordinate",
            {"a", "b1", "b2", "ztop", "zsurf1", "zsurf2"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "ocean_sigma_coordinate",
            {"sigma", "eta", "depth"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "ocean_s_coordinate",
            {"s", "eta", "depth", "a", "b", "depth_c"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "ocean_sigma_z_coordinate",
            {"sigma", "eta", "depth", "depth_c", "zlev"},
            dimless_vertical_coordinates_1_6,
        )
        assert no_missing_terms(
            "ocean_double_sigma_coordinate",
            {"sigma", "depth", "z1", "z2", "a", "href", "k_c"},
            dimless_vertical_coordinates_1_6,
        )

    def test_dimensionless_vertical(self):
        """
        Section 4.3.2
        """
        # Check affirmative compliance
        dataset = self.load_dataset(STATIC_FILES["dimensionless"])
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)

        scored, out_of, messages = get_results(results)

        # all variables checked (2) pass
        assert len(results) == 2
        assert scored == out_of
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        # Check negative compliance -- 3 out of 4 pass

        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        scored, out_of, messages = get_results(results)
        assert len(results) == 4
        assert scored <= out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 2
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        # test with an invalid formula_terms
        dataset.variables["lev2"] = MockVariable(dataset.variables["lev2"])
        lev2 = dataset.variables["lev2"]
        lev2.formula_terms = "a: var1 b:var2 orog:"

        # create a malformed formula_terms attribute and check that it fails
        # 2/4 still pass
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        scored, out_of, messages = get_results(results)

        assert len(results) == 4
        assert scored <= out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 2
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        # blank string is not valid and won't match, ensure this is caught
        lev2.formula_terms = ""
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        assert "§4.3.2: lev2's formula_terms is a required attribute and must be a non-empty string" in results[-1].msgs[0]

    def test_is_time_variable(self):
        var1 = MockVariable()
        var1.standard_name = "time"
        assert is_time_variable("not_time", var1)

        var2 = MockVariable()
        assert is_time_variable("time", var2)

        assert not is_time_variable("not_time", var2)

        var3 = MockVariable()
        var3.axis = "T"
        assert is_time_variable("maybe_time", var3)

        var4 = MockVariable()
        var4.units = "seconds since 1900-01-01"
        assert is_time_variable("maybe_time", var4)

    def test_dimensionless_standard_names(self):
        """Check that dimensionless standard names are properly detected"""
        std_names_xml_root = self.cf._std_names._root
        # canonical_units are K, should be False
        assert not (
            cfutil.is_dimensionless_standard_name(
                std_names_xml_root,
                "sea_water_temperature",
            )
        )
        # canonical_units are 1, should be True
        assert cfutil.is_dimensionless_standard_name(
            std_names_xml_root,
            "sea_water_practical_salinity",
        )
        # canonical_units are 1e-3, should be True
        assert cfutil.is_dimensionless_standard_name(
            std_names_xml_root,
            "sea_water_salinity",
        )

    def test_check_time_coordinate(self):
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_time_coordinate(dataset)
        for r in results:
            assert r.value

        # TEST CONFORMANCE 4.4 REQUIRED 1/2
        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_time_coordinate(dataset)

        scored, out_of, messages = get_results(results)

        assert "time does not have correct time units" in messages
        assert (scored, out_of) == (1, 2)
        # TEST CONFORMANCE 4.4 REQUIRED 2/2, RECOMMENDED 1, 2/2
        dataset = MockTimeSeries()
        # CF reference times should contain "since"
        # The below are all forms are all valid UDUNITS but aren't
        # supported in CF
        time_fmt_string = "seconds {} 0-1-1 23:00"
        for noncompliant_preposition in ("@", "after", "from", "ref"):
            invalid_ref_time = time_fmt_string.format(noncompliant_preposition)
            dataset.variables["time"].units = invalid_ref_time
            results = self.cf.check_time_coordinate(dataset)
            scored, out_of, messages = get_results(results)
            assert scored < out_of
            assert "time does not have correct time units" in messages
        # NB: >= 60 seconds is nonstandard, but isn't actually a CF requirement
        # until CF 1.9 onwards
        dataset.variables["time"].units = "months since 0-1-1 23:00:60"
        dataset.variables["time"].climatology = "nonexistent_variable_reference_only_used_to_test_year_zero_failure"
        results = self.cf.check_time_coordinate(dataset)
        scored, out_of, messages = get_results(results)
        assert scored < out_of
        assert "Using relative time interval of months or years is not recommended for coordinate variable time" in messages

    def test_check_calendar(self):
        """Load a dataset with an invalid calendar attribute (non-comp/bad.nc).
        This dataset has a variable, "time" with  calendar attribute "nope"."""

        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_calendar(dataset)
        for r in results:
            assert r.value

        dataset = self.load_dataset(STATIC_FILES["bad"])
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        # TEST CONFORMANCE 4.4.1 REQUIRED 2, 3 / 5
        bad_month_msg = "For nonstandard calendar on variable time, attribute month_lengths must be supplied as a 12-element integer array"
        assert bad_month_msg in messages

        dataset = MockTimeSeries()
        # no calendar should not raise an issue on time coordinate variables
        del dataset.variables["time"].calendar
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert not messages

        # test case insensivity
        valid_calendars = (
            "GREGORIAN",
            "STANDARD",
            "PROLEPTIC_GREGORIAN",
            "NOLEAP",
            "365_DAY",
            "ALL_LEAP",
            "366_DAY",
            "360_DAY",
            "JULIAN",
            "NONE",
        )
        for calendar_uppercase in valid_calendars:
            # need to make a new MockTimeSeries when attribute deleted for
            # calendar attributes to work properly
            dataset = MockTimeSeries()
            dataset.calendar = calendar_uppercase
            results = self.cf.check_calendar(dataset)
            scored, out_of, messages = get_results(results)
            assert scored == out_of

        # test custom month length calendars
        dataset.variables["time"].calendar = "custom"
        dataset.variables["time"].month_lengths = np.array([30.3], dtype=np.float64)
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert bad_month_msg in messages

        dataset.variables["time"].month_lengths = np.array(
            [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31],
            dtype=int,
        )
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert bad_month_msg not in messages

        # TEST CONFORMANCE 4.4.1 REQUIRED 4,5/5
        leap_month_msg = "When attribute leap_month is supplied for variable time, the value must be a scalar integer between 1 and 12"
        dataset.variables["time"].leap_month = np.array([0], dtype=np.uint8)
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert leap_month_msg in messages

        dataset.variables["time"].leap_month = 2
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert leap_month_msg not in messages
        # TEST CONFORMANCE 4.4.1 RECOMMENDED 1/2
        assert "For time variable time, attribute leap_year must be present if leap_month attribute is defined" in messages

        # TEST CONFORMANCE 4.4.1 REQUIRED 5/5
        leap_year_msg = "When attribute leap_year is supplied for variable time, the value must be a scalar integer"

        dataset.variables["time"].leap_year = ["2.18"]
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert leap_year_msg in messages

        dataset.variables["time"].leap_year = 4
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert leap_year_msg not in messages

        for calendar in ("standard", "gregorian"):
            dataset.variables["time"].calendar = calendar
            dataset.variables["time"].units = "seconds since 1582-10-15T00:00Z"
            # 500 element array with some failing values
            # _FillValue at first element even though should not be present
            # in time coordinate variable to test bad data handling
            # TEST CONFORMANCE 4.4.1 RECOMMENDED 4/4
            dataset.variables["time"][1:] = np.arange(-2, 497)
            results = self.cf.check_calendar(dataset)
            scored, out_of, messages = get_results(results)
            assert messages[-1] == ("Variable time has time values prior to 1582-10-15T00:00Z and utilizes the standard or Gregorian calendar")
            dataset.variables["time"][:] = np.arange(0, 500)
            results = self.cf.check_calendar(dataset)
            scored, out_of, messages = get_results(results)
            assert messages[-1] == ("Variable time has standard or Gregorian calendar and does not cross 1582-10-15T00:00Z")
            # TEST CONFORMANCE 4.4.1 RECOMMENDED 3/4
            if calendar == "gregorian":
                assert 'For time variable time, when using the standard Gregorian calendar, the value "standard" is preferred over "gregorian" for the calendar attribute' in messages

    def test_check_aux_coordinates(self):
        dataset = self.load_dataset(STATIC_FILES["illegal-aux-coords"])
        results = self.cf.check_aux_coordinates(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§5 Coordinate Systems"]
        assert result.msgs == []  # shouldn't have any messages
        assert result.value == (4, 4)

    def test_check_coordinates_attribute_format(self):
        dataset = self.load_dataset(STATIC_FILES["illegal-aux-coords"])
        results = self.cf.check_coordinates_attribute_format(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§5 Coordinate Systems"]
        assert result.msgs == []  # shouldn't have any messages
        assert result.value == (4, 4)

    def test_check_spatiotemporal_dims_have_coordinate_vars(self):
        """
        Section 5.1 Independent Latitude, Longitude, Vertical, and Time Axes:
        When each of a variable’s spatiotemporal dimensions is a latitude, longitude,
        vertical, or time dimension, then each axis is identified by a coordinate variable.
        """
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_spatiotemporal_dims_have_coordinate_vars(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§5.1 Independent Latitude, Longitude, Vertical, and Time Axes"]
        assert result.msgs == []  # shouldn't have any messages
        assert result.value == (0, 0)  # Standard_name checks commented out

    def test_check_invalid_coordinate_attr(self):
        """
        Section 2.5.1. Missing data, valid and actual range of data:
         "Missing data is not allowed in coordinate variables."
        _FillValue or missing_value should not be an attributes of the Coordinate variables.
        """
        dataset = self.load_dataset(STATIC_FILES["example-grid"])
        results = self.cf.check_invalid_coordinate_attr(dataset)
        result_dict = {result.name: result for result in results}
        result = result_dict["§2.5.1. Missing data, valid and actual range of data"]
        assert result.msgs == []  # shouldn't have any messages
        assert result.value == (2, 2)

    def test_check_grid_coordinates(self):
        dataset = self.load_dataset(STATIC_FILES["2dim"])
        results = self.cf.check_grid_coordinates(dataset)
        scored, out_of, messages = get_results(results)
        result_dict = {result.name: result for result in results}
        result = result_dict["§5.6 Horizontal Coordinate Reference Systems, Grid Mappings, Projections"]
        assert result.value == (2, 2)
        assert (scored, out_of) == (2, 2)

    def test_check_two_dimensional(self):
        dataset = self.load_dataset(STATIC_FILES["2dim"])
        results = self.cf.check_grid_coordinates(dataset)
        for r in results:
            assert r.value
        # Need the bad testing
        dataset = self.load_dataset(STATIC_FILES["bad2dim"])
        results = self.cf.check_grid_coordinates(dataset)
        scored, out_of, messages = get_results(results)

        # all variables checked fail (2)
        assert len(results) == 2
        assert scored < out_of
        assert all(r.name == "§5.6 Horizontal Coordinate Reference Systems, Grid Mappings, Projections" for r in results)

    def test_check_reduced_horizontal_grid(self):
        dataset = self.load_dataset(STATIC_FILES["rhgrid"])
        results = self.cf.check_reduced_horizontal_grid(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of
        assert len(results) == 1
        assert all(r.name == "§5.3 Reduced Horizontal Grid" for r in results)

        # load failing ds -- one variable has failing check
        dataset = self.load_dataset(STATIC_FILES["bad-rhgrid"])
        results = self.cf.check_reduced_horizontal_grid(dataset)
        scored, out_of, messages = get_results(results)
        assert scored != out_of
        assert len(results) == 2
        assert len([r for r in results if r.value[0] < r.value[1]]) == 1
        assert all(r.name == "§5.3 Reduced Horizontal Grid" for r in results)

    def test_check_grid_mapping(self):
        dataset = self.load_dataset(STATIC_FILES["mapping"])
        results = self.cf.check_grid_mapping(dataset)

        assert len(results) == 6
        assert len([r.value for r in results.values() if r.value[0] < r.value[1]]) == 0
        expected_name = "§5.6 Horizontal Coordinate Reference Systems, Grid Mappings, Projections"
        assert all(r.name == expected_name for r in results.values())

    def test_is_geophysical(self):
        # check whether string type variable, which are not `cf_role`, are
        # properly processed
        dataset = self.load_dataset(STATIC_FILES["string"])
        if dataset.file_format != "NETCDF4":
            raise RuntimeError(
                "netCDF file of wrong format (not netCDF4) was created for checking",
            )
        try:
            result = cfutil.is_geophysical(dataset, "j")
        except AttributeError:
            pytest.fail(
                "Test probably fails because var.dtype.kind or var.dtype.char was tested on string-type variable. Consider checking for `var.dtype is str`",
            )
        assert not result

    # TODO: overhaul to use netCDF global attributes or mocks and variable
    #       attributes
    def test_check_attr_type(self):
        """
        Check that the check_attr_type method checks
        grid_mapping attribute types correctly.
        """

        # test good
        att_name = "test_att"
        att = np.int64(45)
        att_type = "N"  # numeric
        res = self.cf._check_attr_type(att_name, att_type, att)
        assert res[0]
        assert res[1] is None

        # create a temporary variable and test this only
        nc_obj = MockTimeSeries()
        nc_obj.createVariable("temperature", "d", ("time",))
        nc_obj.variables["temperature"].setncattr("test_att", np.float64(45))
        att_name = "test_att"
        _var = nc_obj.variables["temperature"]
        att = np.float64(45)
        att_type = "D"  # numeric, types should match
        res = self.cf._check_attr_type(att_name, att_type, att, _var)
        assert res[0]
        assert res[1] is None

        att_name = "test_att"
        att = "yo"
        att_type = "S"  # string
        res = self.cf._check_attr_type(att_name, att_type, att)
        assert res[0]
        assert res[1] is None

        # test bad
        att_name = "test_att"
        att = np.int64(45)
        att_type = "S"  # string, but att type is numeric
        res = self.cf._check_attr_type(att_name, att_type, att)
        assert not res[0]
        assert res[1] == "test_att must be a string"

        # test bad
        att_name = "test_att"
        att = "bad"
        att_type = "N"  # numeric, but att type is string
        res = self.cf._check_attr_type(att_name, att_type, att)
        assert not res[0]
        assert res[1] == "test_att must be a numeric type"

        # create a temporary variable and test this only
        nc_obj = MockTimeSeries()
        nc_obj.createVariable("temperature", "d", ("time",))
        nc_obj.variables["temperature"].setncattr("test_att", np.int32(45))
        _var = nc_obj.variables["temperature"]
        att_name = "test_att"
        att = np.int32(2)
        att_type = "D"  # should be same datatypes
        res = self.cf._check_attr_type(att_name, att_type, att, _var)
        assert not res[0]
        assert res[1] == "test_att must be numeric and must be equivalent to float64 dtype"

    def test_check_grid_mapping_attr_condition(self):
        """
        Ensure the check_grid_mapping_attr_condition() method works as expected.
        """

        # test passes
        attr_name = "latitude_of_projection_origin"
        val = 0
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "longitude_of_projection_origin"
        val = 0
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "longitude_of_prime_meridian"
        val = 0
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "scale_factor_at_central_meridian"
        val = 1
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "scale_factor_at_projection_origin"
        val = 1
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "standard_parallel"
        val = 0
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

        attr_name = "straight_vertical_longitude_from_pole"
        val = 0
        res = self.cf._check_grid_mapping_attr_condition(val, attr_name)
        assert res[0]

    def test_check_geographic_region(self):
        dataset = self.load_dataset(STATIC_FILES["bad_region"])
        results = self.cf.check_geographic_region(dataset)
        scored, out_of, messages = get_results(results)

        # only one variable failed this check in this ds out of 2
        assert len(results) == 2
        assert scored < out_of
        assert "6.1.1 'Neverland' specified by 'neverland' is not a valid region" in messages

    def test_check_packed_data_is_same_type_as_variable(self):
        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        results = self.cf.check_packed_data(dataset)
        score, out_of, messages = get_results(results)

        expected_messages = {
            "Type of temp:valid_min attribute (int32) does not match variable type (int64)",
            "Type of temp:valid_max attribute (int32) does not match variable type (int64)",
            "Type of salinity:valid_min attribute (int32) does not match variable type (float64)",
            "Type of salinity:valid_max attribute (int32) does not match variable type (float64)",
        }

        assert score < out_of
        assert expected_messages.issubset(set(messages))

    def test_compress_packed(self):
        """Tests compressed indexed coordinates"""
        dataset = self.load_dataset(STATIC_FILES["reduced_horizontal_grid"])
        results = self.cf.check_compression_gathering(dataset)
        assert results[0].value

        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        results = self.cf.check_compression_gathering(dataset)
        assert not results[0].value
        assert not results[1].value

    # def test_check_all_features_are_same_type(self):
    #    dataset = self.load_dataset(STATIC_FILES["rutgers"])
    #    result = self.cf.check_all_features_are_same_type(dataset)
    #    assert result

    #    dataset = self.load_dataset(STATIC_FILES["featureType"])
    #    result = self.cf.check_all_features_are_same_type(dataset)
    #    assert result

    def test_featureType_is_case_insensitive(self):
        """
        Tests that the featureType attribute is case insensitive
        """
        nc = MockNetCDF()
        nc.featureType = "timeseriesprofile"
        result = self.cf.check_feature_type(nc)
        assert result.value == (1, 1)

        nc.featureType = "timeSeriesProfile"
        result = self.cf.check_feature_type(nc)
        assert result.value == (1, 1)

        nc.featureType = "traJectorYpRofile"
        result = self.cf.check_feature_type(nc)
        assert result.value == (1, 1)

        # This one should fail
        nc.featureType = "timeseriesprofilebad"
        result = self.cf.check_feature_type(nc)
        assert result.value == (0, 1)

    @pytest.mark.parametrize(
        ("feature_type", "cf_roles"),
        [
            # Simple discrete sampling geometries allow one cf_role variable.
            ("tImEsErIeS", ["timeseries_id"]),
            ("profile", ["profile_id"]),
            ("trajectory", ["trajectory_id"]),
            # Compound profile geometries allow one cf_role per structure level.
            ("timeSeriesProfile", ["timeseries_id", "profile_id"]),
            ("trajectoryProfile", ["trajectory_id", "profile_id"]),
        ],
    )
    def test_cf_role_count(self, feature_type, cf_roles):
        ds = MockNetCDF()
        ds.featureType = feature_type

        # The maximum permitted number of cf_role variables should pass.
        for index, cf_role in enumerate(cf_roles):
            variable = ds.createVariable(f"id_{index}", "i4")
            variable.cf_role = cf_role

        result = self.cf.check_cf_role(ds)
        assert result.value[0] == result.value[1]

        # One additional variable with an otherwise valid role should fail.
        extra_variable = ds.createVariable("extra_id", "i4")
        extra_variable.cf_role = cf_roles[0]
        result = self.cf.check_cf_role(ds)
        assert result.value[0] < result.value[1]
        assert (f"For featureType {feature_type} the maximum number of cf_role attributes is {len(cf_roles)}") in result.msgs[0]

    def test_check_units(self):
        """
        Ensure that container variables are not checked for units but geophysical variables are
        """
        dataset = self.load_dataset(STATIC_FILES["units_check"])
        results = self.cf.check_units(dataset)

        # We don't keep track of the variables names for checks that passed, so
        # we can make a strict assertion about how many checks were performed
        # and if there were errors, which there shouldn't be.
        # FIXME (badams): find a better way of grouping together results by
        #                 variable checked instead of checking the number of
        #                 points scored, which should be deprecated, and
        #                 furthermore is fragile and breaks tests when check
        #                 definitions change
        scored, out_of, messages = get_results(results)
        assert scored == out_of
        assert messages == []

    def test_check_standard_name_modifier_units(self):
        """Test that standard name modifiers are properly processed"""
        dataset = MockTimeSeries()

        temp = dataset.createVariable("temperature", "f8", ("time",))
        temp.standard_name = "sea_water_temperature"
        temp.units = "degree_C"

        temp_flag = dataset.createVariable("temp_flag", "i1", ("time",))
        temp_flag.standard_name = "sea_water_temperature status_flag"
        # units should not exist for
        temp_flag.units = "1"

        time_flag = dataset.createVariable("time_flag", "i1", ("time",))
        time_flag.standard_name = "time status_flag"
        time_flag.flag_values = np.array([1, 2], dtype=np.int8)
        time_flag.flag_meanings = "good bad"

        lat_flag = dataset.createVariable("lat_flag", "i1", ("time",))
        lat_flag.standard_name = "latitude status_flag"

        temp.ancillary_variables = "temp_flag"
        scored, out_of, messages = get_results(self.cf.check_units(dataset))
        n_failed = out_of - scored
        assert n_failed == 1
        expected_messages = {
            "units attribute for variable temp_flag must be unset when status_flag standard name modifier is set",
        }
        assert set(messages) == expected_messages

        del temp_flag.units
        scored, out_of, messages = get_results(self.cf.check_units(dataset))
        assert scored == out_of

        dataset.createVariable("temp_counts", "i1", ("time",))
        temp.ancillary_variables += " temp_counts"

    def test_check_duplicates(self):
        """
        Test to verify that the check identifies duplicate axes. Load the
        duplicate_axis.nc dataset and verify the duplicate axes are accounted
        for.
        """

        dataset = self.load_dataset(STATIC_FILES["duplicate_axis"])
        results = self.cf.check_duplicate_axis(dataset)
        scored, out_of, messages = get_results(results)

        # only one check run here, so we can directly compare all the values
        assert scored != out_of
        assert messages[0] == "'temp' has duplicate axis X defined by [lon_rho, lon_u]"

    def test_check_multi_dimensional_coords(self):
        """
        Test to verify that multi dimensional coordinates are checked for
        sharing names with dimensions
        """
        dataset = self.load_dataset(STATIC_FILES["multi-dim-coordinates"])
        results = self.cf.check_multi_dimensional_coords(dataset)
        scored, out_of, messages = get_results(results)

        # 4 variables were checked in this ds, 2 of which passed
        assert len(results) == 4
        assert len([r for r in results if r.value[0] < r.value[1]]) == 2
        assert all(r.name == "§5 Coordinate Systems" for r in results)

    def test_64bit(self):
        dataset = self.load_dataset(STATIC_FILES["ints64"])
        suite = CheckSuite()
        suite.checkers = {"cf": CF1_6Check}
        # suite.run(dataset, "cf")
        suite.run_all(dataset, ["cf"], skip_checks=["cf"])

    def test_variable_feature_check(self):
        # non-compliant dataset -- 1/1 fail
        dataset = self.load_dataset(STATIC_FILES["bad-trajectory"])
        results = self.cf.check_variable_features(dataset)
        scored, out_of, messages = get_results(results)
        assert len(results) == 2
        assert scored < out_of
        assert len([r for r in results if r.value[0] < r.value[1]]) == 1
        assert all(r.name == "§9.1 Features and feature types" for r in results)

        # compliant dataset
        dataset = self.load_dataset(STATIC_FILES["trajectory-complete"])
        results = self.cf.check_variable_features(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of

        # compliant(?) dataset
        dataset = self.load_dataset(STATIC_FILES["trajectory-implied"])
        results = self.cf.check_variable_features(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of

    def test_check_cell_methods(self):
        """Load a dataset (climatology.nc) and check the cell methods.
        This dataset has variable "temperature" which has valid cell_methods
        format, cell_methods attribute, and valid names within the
        cell_methods attribute."""

        dataset = self.load_dataset(STATIC_FILES["climatology"])
        results = self.cf.check_cell_methods(dataset)
        scored, out_of, messages = get_results(results)

        # use itertools.chain() to unpack the lists of messages
        results_list = list(chain(*(r.msgs for r in results if r.msgs)))

        # check the results only have expected headers
        assert {r.name for r in results}.issubset(
            {"§7.1 Cell Boundaries", "§7.3 Cell Methods"},
        )

        # check that all the expected variables have been hit
        assert all("temperature" in msg for msg in results_list)

        # check that all the results have come back passing
        assert all(r.value[0] == r.value[1] for r in results)

        # create a temporary variable and test this only
        nc_obj = MockTimeSeries()
        nc_obj.createVariable("temperature", "d", ("time",))

        temp = nc_obj.variables["temperature"]
        temp.cell_methods = "lat: lon: mean depth: mean (interval: 20 meters)"
        results = self.cf.check_cell_methods(nc_obj)
        # invalid components 'lat' and 'lon' (the spec uses 'latitude' /
        # 'longitude' as the CF §7.3.4 collapsed-dim tokens, not the
        # abbreviated forms). 'depth' is one of the §7.3.4 reserved names
        # and IS valid even though the variable has no explicit depth
        # coord. Total: 2 invalid components, so score != out_of.
        scored, out_of, messages = get_results(results)
        assert scored != out_of

        # CF §7.3.4 collapsed-dim tokens: each one should validate without
        # an explicit coordinate variable, mirroring the existing 'area'
        # special case. Regression for the previously-missing names.
        for token in ("longitude", "latitude", "height", "altitude", "depth", "pressure"):
            temp.cell_methods = f"{token}: time: mean"
            results = self.cf.check_cell_methods(nc_obj)
            scored, out_of, messages = get_results(results)
            assert scored == out_of, f"§7.3.4 collapsed-dim token {token!r} should validate but messages were: {messages}"

        temp.cell_methods = "lat: lon: mean depth: mean (interval: x whizbangs)"
        results = self.cf.check_cell_methods(nc_obj)
        scored, out_of, messages = get_results(results)

        # check non-standard comments are gauged correctly
        temp.cell_methods = "lat: lon: mean depth: mean (comment: should not go here interval: 2.5 m)"
        results = self.cf.check_cell_methods(nc_obj)
        scored, out_of, messages = get_results(results)

        assert '§7.3.3 The non-standard "comment:" element must come after any standard elements in cell_methods for variable temperature' in messages

        # standalone comments require no keyword
        temp.cell_methods = "lon: mean (This is a standalone comment)"
        results = self.cf.check_cell_methods(nc_obj)
        scored, out_of, messages = get_results(results)
        assert "standalone" not in messages

        # check that invalid keywords dealt with
        temp.cell_methods = "lat: lon: mean depth: mean (invalid_keyword: this is invalid)"
        results = self.cf.check_cell_methods(nc_obj)
        scored, out_of, messages = get_results(results)
        assert '§7.3.3 Invalid cell_methods keyword "invalid_keyword:" for variable temperature. Must be one of [interval, comment]' in messages

        # check that "parenthetical elements" are well-formed (they should not be)
        temp.cell_methods = "lat: lon: mean depth: mean (interval 0.2 m interval: 0.01 degrees)"
        results = self.cf.check_cell_methods(nc_obj)
        scored, out_of, messages = get_results(results)
        assert "§7.3.3 Parenthetical content inside temperature:cell_methods is not well formed: interval 0.2 m interval: 0.01 degrees" in messages

    # --------------------------------------------------------------------------------
    # Utility Method Tests
    # --------------------------------------------------------------------------------

    def test_temporal_unit_conversion(self):
        assert cfutil.units_convertible("hours", "seconds")
        assert not cfutil.units_convertible("hours", "hours since 2000-01-01")

    def test_units_temporal(self):
        assert units_temporal("hours since 2000-01-01")
        assert not units_temporal("hours")
        assert not units_temporal("days since the big bang")


class TestCF1_7(BaseTestCase):
    """Extends the CF 1.6 tests. Most of the tests remain the same."""

    def setup_method(self):
        """Initialize a CF1_7Check object."""

        self.cf = CF1_7Check()

    def test_check_external_variables(self):
        dataset = MockTimeSeries()
        # bad type should be ignored here and instead handled by CF Appendix A
        dataset.external_variables = 1
        result = self.cf.check_external_variables(dataset)
        assert result.value[0] == result.value[1] == 0
        dataset.external_variables = "ext1 ext2 ext3"
        result = self.cf.check_external_variables(dataset)
        assert result.value[0] == result.value[1]
        # TEST CONFORMANCE 2.6.3 REQUIRED 2/2
        # dataset should not contain any external variables which are present in
        # the dataset's variables
        dataset.createVariable("ext3", "i4", ())
        result = self.cf.check_external_variables(dataset)
        assert result.value[0] < result.value[1]
        assert (
            "Global attribute external_variables should not have any "
            "variable names which are present in the dataset. Currently, "
            "the following names appear in both external_variables "
            "and the dataset's variables: {'ext3'}" in result.msgs
        )

    def test_check_actual_range(self):
        """Test the check_actual_range method works as expected"""

        # using a with block closes the ds; for checks operating on the data, we need
        # to initialize and then manually close

        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))  # dtype=double, dims=time
        # test that if the variable doesn't have an actual_range attr, no score
        result = self.cf.check_actual_range(dataset)
        assert result == []
        dataset.close()

        # NOTE this is a data check
        # if variable values are equal, actual_range should not exist
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))  # dtype=double, dims=time
        dataset.variables["a"][0:500] = 0  # set all 500 vals to 0
        dataset.variables["a"].setncattr("actual_range", [1])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score < out_of
        assert len(messages) == 1
        assert messages[0] == "actual_range of 'a' must be 2 elements"
        dataset.close()

        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))  # dtype=double, dims=time
        dataset.variables["a"][0] = 0  # set some arbitrary val so not all equal
        dataset.variables["a"].setncattr("actual_range", [1])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score < out_of
        assert len(messages) == 1
        assert messages[0] == "actual_range of 'a' must be 2 elements"
        dataset.close()

        # NOTE this is a data check
        # check equality to min and max values
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))
        dataset.variables["a"][0] = -299  # set some arbitrary minimum
        dataset.variables["a"][1] = 10e36  # set some arbitrary max > _FillValue default
        dataset.variables["a"].setncattr("actual_range", [0, 0])  # should fail
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score < out_of
        assert len(messages) == 1
        assert messages[0] == "actual_range elements of 'a' inconsistent with its min/max values"
        dataset.close()

        # case If the data is packed and valid_range is defined
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))
        dataset.variables["a"][0] = 1
        dataset.variables["a"][1] = 2
        dataset.variables["a"].add_offset = 2.0
        dataset.variables["a"].scale_factor = 10
        dataset.variables["a"].setncattr("actual_range", [12, 22])
        dataset.variables["a"].setncattr("valid_range", [0, 100])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score == out_of
        assert len(messages) == 0
        dataset.close()

        # check that scale_factor operates properly to min and max values
        # case If _FillValues is used
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",), fill_value=9999.9)
        dataset.variables["a"][0] = 1
        dataset.variables["a"][1] = 2
        dataset.variables["a"].add_offset = 2.0
        dataset.variables["a"].scale_factor = 10
        # Check against set _FillValue to ensure it's not accidentally slipping
        # by.
        dataset.variables["a"].setncattr("actual_range", [12, 22])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score == out_of
        assert len(messages) == 0
        dataset.close()

        # check equality to valid_range attr
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))
        dataset.variables["a"][0] = -299  # set some arbitrary val to not all equal
        dataset.variables["a"][1] = 10e36  # set some arbitrary max > _FillValue default
        dataset.variables["a"].setncattr("valid_range", [1, 3])  # should conflict
        dataset.variables["a"].setncattr("actual_range", [-299, 10e36])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score < out_of
        assert len(messages) == 1
        assert messages[0] == '"a"\'s actual_range must be within valid_range'
        dataset.close()

        # check equality to valid_min and valid_max values
        dataset = MockTimeSeries()
        dataset.createVariable("a", "d", ("time",))
        dataset.variables["a"][0] = -299  # set some arbitrary minimum
        dataset.variables["a"][1] = 10e36  # set some arbitrary max > _FillValue default
        dataset.variables["a"].setncattr("valid_min", 42)  # conflicting valid_min/max
        dataset.variables["a"].setncattr("valid_max", 45)
        dataset.variables["a"].setncattr("actual_range", [-299, 10e36])
        result = self.cf.check_actual_range(dataset)
        score, out_of, messages = get_results(result)
        assert score < out_of
        assert len(messages) == 2
        assert messages[0] == '"a"\'s actual_range first element must be >= valid_min (42)'
        assert messages[1] == '"a"\'s actual_range second element must be <= valid_max (45)'
        dataset.close()

    def test_check_cell_boundaries(self):
        """
        Check our over-ridden check_cell_boundaries method behaves as expected
        """

        dataset = self.load_dataset(STATIC_FILES["grid-boundaries"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 2)

        dataset = self.load_dataset(STATIC_FILES["cf_example_cell_measures"])
        results = self.cf.check_cell_boundaries(dataset)

        dataset = self.load_dataset(STATIC_FILES["bad_data_type"])
        results = self.cf.check_cell_boundaries(dataset)

        dataset = self.load_dataset(STATIC_FILES["bounds_bad_order"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        # Make sure that the rgrid coordinate variable isn't checked for standard_name
        assert (score, out_of) == (0, 2)

        dataset = self.load_dataset(STATIC_FILES["bounds_bad_num_coords"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 2)

        dataset = self.load_dataset(STATIC_FILES["1d_bound_bad"])
        results = self.cf.check_cell_boundaries(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 2)

        # if the variable has formula_terms, the bounds var must also
        with MockTimeSeries() as dataset:
            dataset.createVariable("a", "d", ("time",))
            dataset.createVariable("b", "d", ("time",))
            dataset.variables["a"].setncattr("bounds", "b")  # set bounds variable
            dataset.variables["a"].setncattr("formula_terms", "test")
            results = self.cf.check_cell_boundaries(dataset)
            score, out_of, messages = get_results(results)
            assert score < out_of
            assert "'a' has 'formula_terms' attr, bounds variable 'b' must also have 'formula_terms'" in messages

    def _make_bounds_dataset(
        self,
        centers,
        bnds,
        *,
        coord_name="rlon",
        is_longitude=True,
        center_dtype=np.float64,
        bnds_dtype=np.float64,
    ):
        """Build a minimal dataset with one coord variable and its bounds.

        Helper for ``check_cell_boundaries_interval`` tests.
        """
        centers = np.asarray(centers, dtype=center_dtype)
        bnds = np.asarray(bnds, dtype=bnds_dtype)
        dataset = MockTimeSeries()
        dataset.createDimension(f"{coord_name}_d", centers.shape[0])
        dataset.createDimension(f"{coord_name}_nv", bnds.shape[1])
        cvar = dataset.createVariable(coord_name, center_dtype, (f"{coord_name}_d",))
        bvar = dataset.createVariable(
            f"{coord_name}_bnds",
            bnds_dtype,
            (f"{coord_name}_d", f"{coord_name}_nv"),
        )
        cvar.bounds = f"{coord_name}_bnds"
        cvar.axis = "X" if is_longitude else "Y"
        cvar.standard_name = "longitude" if is_longitude else "latitude"
        cvar.units = "degrees_east" if is_longitude else "degrees_north"
        cvar[:] = centers
        bvar[:] = bnds
        return dataset

    def test_check_cell_boundaries_interval(self):
        """
        7.1 Cell Boundaries
        Recommendations: (1/2)
        The points specified by a coordinate or auxiliary coordinate variable
        should lie within, or on the boundary, of the cells specified by the
        associated boundary variable.

        The check emits one Result per coordinate variable: pass if every
        center lies within the bounding box of its cell's vertices.
        """

        # Original scenario: two cells, second center (-99.5) lies outside its
        # (-99, -98) cell → the whole coordinate fails.
        dataset = self._make_bounds_dataset(
            centers=[-97.5, -99.5],
            bnds=[[-97, -98], [-98, -99]],
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 1)
        assert any("1 point(s)" in m for m in messages)

    def test_check_cell_boundaries_interval_all_inside(self):
        """Interval (N, 2) bounds, every center inside → pass."""
        dataset = self._make_bounds_dataset(
            centers=[-97.5, -98.5, -99.5],
            bnds=[[-97, -98], [-98, -99], [-99, -100]],
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (1, 1)
        assert messages == []

    def test_check_cell_boundaries_interval_descending_bounds(self):
        """Descending (N, 2) bounds must be handled correctly."""
        # Center 0.5 inside a descending cell [1, 0]; center 2.0 outside [1, 0].
        dataset = self._make_bounds_dataset(
            centers=[0.5, 2.0],
            bnds=[[1.0, 0.0], [1.0, 0.0]],
            coord_name="rlat",
            is_longitude=False,
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 1)
        assert any("1 point(s)" in m for m in messages)

    def test_check_cell_boundaries_polygonal_bounds(self):
        """Polygonal (N, nvertices > 2) bounds: center inside the vertex box → pass."""
        # 3 cells, each with 4 vertices; all centers inside bounding boxes.
        dataset = self._make_bounds_dataset(
            centers=[10.0, 20.0, 30.0],
            bnds=[
                [9.0, 11.0, 10.5, 9.5],
                [19.0, 21.0, 20.5, 19.5],
                [29.0, 31.0, 30.5, 29.5],
            ],
            coord_name="lat_unstruct",
            is_longitude=False,
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (1, 1)

        # Now move the second center outside its (19, 21) bounding box.
        dataset2 = self._make_bounds_dataset(
            centers=[10.0, 25.0, 30.0],
            bnds=[
                [9.0, 11.0, 10.5, 9.5],
                [19.0, 21.0, 20.5, 19.5],
                [29.0, 31.0, 30.5, 29.5],
            ],
            coord_name="lat_unstruct",
            is_longitude=False,
        )
        results = self.cf.check_cell_boundaries_interval(dataset2)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 1)
        assert any("1 point(s)" in m for m in messages)

    def test_check_cell_boundaries_interval_float_precision(self):
        """float32 coord vs float64 bounds must not trigger precision-noise flags."""
        # float32 rounds -75.013 to -75.01300048828125; bounds stored as float64
        # with exact -75.013. Old bounding-box test without a tolerance would
        # report a spurious violation.
        dataset = self._make_bounds_dataset(
            centers=np.array([-75.013], dtype=np.float32),
            bnds=np.array([[-75.013, -74.9]], dtype=np.float64),
            coord_name="lat_precision",
            is_longitude=False,
            center_dtype=np.float32,
            bnds_dtype=np.float64,
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (1, 1)
        assert messages == []

    def test_check_cell_boundaries_interval_longitude_wrap(self):
        """Antimeridian-crossing cell: center +179.5° in cell [+179°, -179°] → pass."""
        dataset = self._make_bounds_dataset(
            centers=[179.5],
            bnds=[[179.0, -179.0]],
            coord_name="lon_wrap",
            is_longitude=True,
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (1, 1)
        assert messages == []

        # Non-wrap outside: center +20° with cell [0°, 10°] → fail.
        dataset2 = self._make_bounds_dataset(
            centers=[20.0],
            bnds=[[0.0, 10.0]],
            coord_name="lon_no_wrap",
            is_longitude=True,
        )
        results = self.cf.check_cell_boundaries_interval(dataset2)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (0, 1)
        assert any("1 point(s)" in m for m in messages)

    def _make_2d_curvilinear_dataset(self, lon_centers, lat_centers, *, wrap_seam=False):
        """Build a 3x4 curvilinear MockTimeSeries with bounds (3, 4, 4)."""
        lat_bnds = np.empty((3, 4, 4), dtype=np.float64)
        lon_bnds = np.empty((3, 4, 4), dtype=np.float64)
        for j in range(3):
            for i in range(4):
                lat_bnds[j, i, :] = [
                    lat_centers[j, i] - 5,
                    lat_centers[j, i] - 5,
                    lat_centers[j, i] + 5,
                    lat_centers[j, i] + 5,
                ]
                lon_bnds[j, i, :] = [
                    lon_centers[j, i] - 0.5,
                    lon_centers[j, i] + 0.5,
                    lon_centers[j, i] + 0.5,
                    lon_centers[j, i] - 0.5,
                ]
        if wrap_seam:
            # Force the antimeridian wrap on cell [1, 0].
            lon_bnds[1, 0, :] = [179.0, -179.0, -179.0, 179.0]

        dataset = MockTimeSeries()
        dataset.createDimension("j", 3)
        dataset.createDimension("i", 4)
        dataset.createDimension("nv", 4)
        for name, vals, std, units in (
            ("lat2d", lat_centers, "latitude", "degrees_north"),
            ("lon2d", lon_centers, "longitude", "degrees_east"),
        ):
            v = dataset.createVariable(name, np.float64, ("j", "i"))
            v.standard_name = std
            v.units = units
            v.bounds = f"{name}_bnds"
            v[:] = vals
        for name, vals in (("lat2d_bnds", lat_bnds), ("lon2d_bnds", lon_bnds)):
            v = dataset.createVariable(name, np.float64, ("j", "i", "nv"))
            v[:] = vals
        return dataset

    def test_check_cell_boundaries_interval_2d_curvilinear_pass(self):
        """2-D curvilinear ``(J, I)`` centers with bounds ``(J, I, 4)``,
        every center inside its bounding box. Regression test that the
        bounding-box test broadcasts correctly for 2-D shapes."""
        lat_centers = np.array(
            [[10.0] * 4, [20.0] * 4, [30.0] * 4],
            dtype=np.float64,
        )
        lon_centers = np.array(
            [
                [-10.0, 0.0, 10.0, 20.0],
                [-10.0, 10.0, 20.0, 30.0],
                [-10.0, 0.0, 10.0, 20.0],
            ],
            dtype=np.float64,
        )
        dataset = self._make_2d_curvilinear_dataset(lon_centers, lat_centers)
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        # Two coords (lat2d, lon2d) -> two Results, both pass.
        assert (score, out_of) == (2, 2)
        assert messages == []

    def test_check_cell_boundaries_interval_2d_curvilinear_wrap(self):
        """2-D curvilinear grid with one antimeridian-crossing cell: the
        longitude-wrap branch runs on a 2-D shape (regression for the
        UKESM1-0-LL ``tos`` broadcast failure reported on PR #1292)."""
        lat_centers = np.array(
            [[10.0] * 4, [20.0] * 4, [30.0] * 4],
            dtype=np.float64,
        )
        # Cell [1, 0]: center 179.5°, bounds will be forced to the seam.
        lon_centers = np.array(
            [
                [-10.0, 0.0, 10.0, 20.0],
                [179.5, 10.0, 20.0, 30.0],
                [-10.0, 0.0, 10.0, 20.0],
            ],
            dtype=np.float64,
        )
        dataset = self._make_2d_curvilinear_dataset(
            lon_centers,
            lat_centers,
            wrap_seam=True,
        )
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        assert (score, out_of) == (2, 2)
        assert messages == []

    def test_check_cell_boundaries_interval_2d_curvilinear_fail(self):
        """2-D curvilinear grid with one center deliberately outside its
        bounding box: the failure path must report the coord and a count."""
        lat_centers = np.array(
            [[10.0] * 4, [20.0] * 4, [30.0] * 4],
            dtype=np.float64,
        )
        lon_centers = np.array(
            [
                [-10.0, 0.0, 10.0, 20.0],
                [-10.0, 10.0, 20.0, 30.0],
                [-10.0, 0.0, 10.0, 20.0],
            ],
            dtype=np.float64,
        )
        dataset = self._make_2d_curvilinear_dataset(lon_centers, lat_centers)
        # Move cell [2, 2]'s lon bounds away from its center (10.0).
        dataset.variables["lon2d_bnds"][2, 2, :] = [50.0, 51.0, 51.0, 50.0]
        results = self.cf.check_cell_boundaries_interval(dataset)
        score, out_of, messages = get_results(results)
        # lat2d still passes; lon2d fails with 1 offending point.
        assert (score, out_of) == (1, 2)
        assert any("1 point(s)" in m for m in messages)
        assert any("lon2d" in m for m in messages)

    def test_cell_measures(self):
        # create a temporary variable and test this only
        with MockTimeSeries() as dataset:
            dataset.createVariable("PS", "d", ("time",))  # dtype=double, dims=time
            dataset.variables["PS"].setncattr("cell_measures", "area: cell_area")
            # ensure the cell_measures var is in the dataset
            dataset.createVariable("cell_area", "d", ("time",))
            dataset.variables["cell_area"].setncattr("units", "m2")

            # run the check
            results = self.cf.check_cell_measures(dataset)
            score, out_of, messages = get_results(results)
            assert (score == out_of) and (score > 0)

            # bad measure, not area or volume
            dataset.variables["PS"].cell_measures = "length: cell_area"
            results = self.cf.check_cell_measures(dataset)
            score, out_of, messages = get_results(results)
            assert (
                "The cell_measures attribute for variable PS is formatted "
                "incorrectly. It should take the form of 'area: cell_var', "
                "'volume: cell_var', or multiple such pairs separated by spaces "
                "(e.g. 'area: a volume: v'), where each cell_var is an existing "
                "variable describing the cell measures." in messages
            )

            # proper measure type, but referenced variable does not exist
            dataset.variables["PS"].cell_measures = "area: NONEXISTENT_VAR"
            results = self.cf.check_cell_measures(dataset)
            score, out_of, messages = get_results(results)
            assert "Cell measure variable NONEXISTENT_VAR referred to by PS is not present in dataset or external variables" in messages

            dataset.variables["PS"].cell_measures = "area: no_units"
            dataset.createVariable("no_units", "i2", ())
            results = self.cf.check_cell_measures(dataset)
            score, out_of, messages = get_results(results)
            assert "Cell measure variable no_units is required to have units attribute defined" in messages

        # cell_area variable is in
        # the global attr "external_variables"

        dataset = MockTimeSeries()
        dataset.createVariable("PS", "d", ("time",))  # dtype=double, dims=time
        dataset.variables["PS"].setncattr("cell_measures", "area: cell_area")
        dataset.setncattr("external_variables", "cell_area")

        # run the check
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        assert score > 0
        assert score == out_of

        # Non-string external variables, just treat as empty
        dataset.setncattr("external_variables", 1)
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        message = "Cell measure variable cell_area referred to by PS is not present in dataset or external variables"

        # now test a dataset with a poorly formatted cell_measure attr
        dataset = self.load_dataset(STATIC_FILES["bad_cell_measure1"])
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        expected_message = (
            "The cell_measures attribute for variable PS is formatted incorrectly. "
            "It should take the form of 'area: cell_var', 'volume: cell_var', or "
            "multiple such pairs separated by spaces (e.g. 'area: a volume: v'), "
            "where each cell_var is an existing variable describing the cell measures."
        )
        assert expected_message in messages

        # test a dataset where the cell_measure attr is not in the dataset or external_variables
        # check for the variable should fail
        dataset = self.load_dataset(STATIC_FILES["bad_cell_measure2"])
        results = self.cf.check_cell_measures(dataset)
        score, out_of, messages = get_results(results)
        message = "Cell measure variable box_area referred to by PS is not present in dataset or external variables"
        assert message in messages

    def test_variable_features(self):
        with MockTimeSeries() as dataset:
            # I hope to never see an attribute value like this, but since
            # it's case insensitive, it still should work
            dataset.featureType = "tImEsERiEs"
            # dimensionless variable for cf_role
            station = dataset.createVariable("station", "i", ())
            station.cf_role = "timeseries_id"
            results = self.cf.check_variable_features(dataset)
            score, out_of, messages = get_results(results)
            assert score == out_of and score > 0

    def test_process_vdatum(self):
        # first, we set up a mock SQLite database
        conn_str = ":memory:"
        conn = sqlite3.connect(conn_str)
        cur = conn.cursor()
        # create alias and vertical datum tables without
        # triggers
        cur.execute(
            """
        CREATE TABLE alias_name(
            table_name TEXT NOT NULL CHECK (table_name IN (
                    'unit_of_measure', 'celestial_body', 'ellipsoid',
                    'area', 'prime_meridian', 'geodetic_datum', 'vertical_datum', 'geodetic_crs',
                    'projected_crs', 'vertical_crs', 'compound_crs', 'conversion', 'grid_transformation',
                    'helmert_transformation', 'other_transformation', 'concatenated_operation')),
            auth_name TEXT NOT NULL CHECK (length(auth_name) >= 1),
            code TEXT NOT NULL CHECK (length(code) >= 1),
            alt_name TEXT NOT NULL CHECK (length(alt_name) >= 2),
            source TEXT
        );
        """,
        )
        cur.execute(
            """
        CREATE TABLE vertical_datum (
            auth_name TEXT NOT NULL CHECK (length(auth_name) >= 1),
            code TEXT NOT NULL CHECK (length(code) >= 1),
            name TEXT NOT NULL CHECK (length(name) >= 2),
            description TEXT,
            scope TEXT,
            area_of_use_auth_name TEXT NOT NULL,
            area_of_use_code TEXT NOT NULL,
            deprecated BOOLEAN NOT NULL CHECK (deprecated IN (0, 1)),
            CONSTRAINT pk_vertical_datum PRIMARY KEY (auth_name, code)
        );
        """,
        )
        cur.execute(
            """INSERT INTO alias_name VALUES
                       ('vertical_datum', 'EPSG', '5103', 'NAVD88', 'EPSG');
                    """,
        )

        cur.execute(
            """INSERT INTO vertical_datum VALUES
                    ('EPSG', '5101', 'Ordnance Datum Newlyn', NULL, NULL,
                     'EPSG', '2792', '0')""",
        )

        cur.close()

        assert self.cf._process_v_datum_str("NAVD88", conn)
        assert self.cf._process_v_datum_str("Ordnance Datum Newlyn", conn)
        # NAD83 isn't a vertical datum to begin with, expect failure
        assert not self.cf._process_v_datum_str("NAD83", conn)
        conn.close()

    def test_check_grid_mapping_crs_wkt(self):
        dataset = self.load_dataset(STATIC_FILES["mapping"])
        valid_crs_check = copy.deepcopy(self.cf)
        dataset.variables["wgs84"] = MockVariable(dataset.variables["wgs84"])
        dataset.variables["wgs84"].crs_wkt = 1
        results = self.cf.check_grid_mapping(dataset)
        score, out_of, messages = get_results(results)
        assert "crs_wkt attribute must be a string" in messages
        # test with an invalid OGC CRS WKT string
        dataset.variables["wgs84"].crs_wkt = "EPSG:3785"
        results = self.cf.check_grid_mapping(dataset)
        # reuses and appends to old messages, but this is OK since we only need
        # to check that the invalid CRS string message was added
        score, out_of, messages = get_results(results)
        begin_crs_err_msg = "Cannot parse crs_wkt attribute to CRS using Proj4"
        invalid_crs_str = any(s.startswith(begin_crs_err_msg) for s in messages)
        assert invalid_crs_str

        assert "crs_wkt attribute must be a string" in messages
        score, out_of, messages = get_results(results)

        valid_crs_wkt = """PROJCS ["OSGB 1936 / British National Grid",
      GEOGCS ["OSGB 1936",
        DATUM ["OSGB 1936", SPHEROID ["Airy 1830", 6377563.396, 299.3249646]],
        PRIMEM ["Greenwich", 0],
        UNIT ["degree", 0.0174532925199433]],
      PROJECTION ["Transverse Mercator"],
      PARAMETER ["False easting", 400000],
      PARAMETER ["False northing", -100000],
      PARAMETER ["Longitude of natural origin", -2.0],
      PARAMETER ["Latitude of natural origin", 49.0],
      PARAMETER ["Scale factor at natural origin", 0.9996012717],
      UNIT ["metre", 1.0]]"""

        dataset.variables["wgs84"].crs_wkt = valid_crs_wkt
        results = valid_crs_check.check_grid_mapping(dataset)
        score, out_of, messages = get_results(results)
        # without false_easting warning in current file
        msg_len = len(
            [m for m in messages if m != "false_easting is a required attribute for grid mapping stereographic"],
        )
        assert msg_len == 0

    def test_check_grid_mapping_coordinates(self):
        """
        Checks that coordinates variables referred to by a grid mapping
        are well-formed and exist.
        """
        dataset = self.load_dataset(STATIC_FILES["grid_mapping_coordinates"])
        valid_grid_mapping = copy.deepcopy(self.cf)
        valid_grid_mapping_2 = copy.deepcopy(self.cf)
        dataset.variables["temp"] = MockVariable(dataset.variables["temp"])
        results = self.cf.check_grid_mapping(dataset)
        assert results["temp"].value[0] == results["temp"].value[1]
        malformed_sep = "crsOSGB: x y : lat lon"
        dataset.variables["temp"].grid_mapping = malformed_sep
        results = valid_grid_mapping.check_grid_mapping(dataset)
        assert "Could not consume entire grid_mapping expression, please check for well-formedness" in results["temp"].msgs
        assert results["temp"].value[0] < results["temp"].value[1]
        malformed_var = "crsOSGB: x y_null z_null"
        dataset.variables["temp"].grid_mapping = malformed_var
        results = valid_grid_mapping_2.check_grid_mapping(dataset)
        assert [
            "Coordinate-related variable y_null referenced by grid_mapping variable crsOSGB must exist in this dataset",
            "Coordinate-related variable z_null referenced by grid_mapping variable crsOSGB must exist in this dataset",
        ] == results["temp"].msgs
        assert results["temp"].value[0] < results["temp"].value[1]

    def test_check_grid_mapping_vert_datum_geoid_name(self):
        """Checks that geoid_name works proerly"""
        dataset = self.load_dataset(STATIC_FILES["mapping"])
        dataset.variables["wgs84"] = MockVariable(dataset.variables["wgs84"])
        dataset.variables["wgs84"].geoid_name = "NAVD88"
        dataset.variables["wgs84"].geopotential_datum_name = "WGS84"
        geoid_name_good = copy.deepcopy(self.cf)
        geopotential_datum_name_bad = copy.deepcopy(self.cf)
        results = self.cf.check_grid_mapping(dataset)
        score, out_of, messages = get_results(results)
        assert "Cannot have both 'geoid_name' and 'geopotential_datum_name' attributes in grid mapping variable 'wgs84'" in messages
        del dataset.variables["wgs84"].geopotential_datum_name
        results = geoid_name_good.check_grid_mapping(dataset)
        assert results["wgs84"].value[0] == results["wgs84"].value[1]
        # WGS84 isn't a valid vertical datum name, of course
        dataset.variables["wgs84"].geopotential_datum_name = "WGS84"
        del dataset.variables["wgs84"].geoid_name
        results = geopotential_datum_name_bad.check_grid_mapping(dataset)
        assert results["wgs84"].value[0] < results["wgs84"].value[1]
        assert "Vertical datum value 'WGS84' for attribute 'geopotential_datum_name' in grid mapping variable 'wgs84' is not valid" in results["wgs84"].msgs

    def test_check_conventions_are_cf_1_7(self):
        """Ensure the check_conventions_are_cf_1_7() check works as expected"""

        # create a temporary variable and test this only
        with MockTimeSeries() as dataset:
            # no Conventions attribute
            result = self.cf.check_conventions_version(dataset)
            assert not result.value

        with MockTimeSeries() as dataset:
            # incorrect Conventions attribute
            dataset.setncattr("Conventions", "CF-1.9999")
            result = self.cf.check_conventions_version(dataset)
            assert not result.value

        with MockTimeSeries() as dataset:
            # correct Conventions attribute
            dataset.setncattr("Conventions", "CF-1.7, ACDD-1.3")
            result = self.cf.check_conventions_version(dataset)
            assert result.value

    def test_warn_on_deprecated_standard_name_modifiers(self):
        ds = MockTimeSeries()
        # normally, you'd set up a parent physical variable with
        # ancillary_variables, but we only want to check bad standard name
        # modifiers here
        temp_counts = ds.createVariable("temp_counts", "i4", ("time",))
        temp_counts.standard_name = "sea_water_temperature number_of_observations"
        temp_flag = ds.createVariable("temp_flag", "i1", ("time",))
        temp_flag.standard_name = "sea_water_temperature status_flag"
        with pytest.warns(UserWarning):
            self.cf.check_standard_name_deprecated_modifiers(ds)

    def test_appendix_d(self):
        """
        CF 1.7
        Appendix D

        As the CF-1.7 dimensionless vertical coordinates dict extends the 1.6 version,
        this test only examines the extensions made there.
        """

        # For each of the listed dimensionless vertical coordinates,
        # verify that the formula_terms match the provided set of terms
        assert no_missing_terms(
            "ocean_s_coordinate_g1",
            {"s", "C", "eta", "depth", "depth_c"},
            dimless_vertical_coordinates_1_7,
        )
        assert no_missing_terms(
            "ocean_s_coordinate_g2",
            {"s", "C", "eta", "depth", "depth_c"},
            dimless_vertical_coordinates_1_7,
        )

    def test_check_dimensionless_vertical_coordinate_1_7(self):
        """
        Unit test for _check_dimensionless_vertical_coordinate_1_7 method.
        """
        # IMPLEMENTATION 3.1 Recommended
        deprecated_units = ["level", "layer", "sigma_level"]

        ret_val = []

        # create mock dataset for test; create three variables, one as dimensionless
        with MockTimeSeries() as dataset:
            dataset.createVariable("lev", "d")  # dtype=double, dims=1
            dataset.variables["lev"].setncattr(
                "standard_name",
                "atmosphere_sigma_coordinate",
            )
            dataset.variables["lev"].setncattr(
                "formula_terms",
                "sigma: lev ps: PS ptop: PTOP",
            )

            dataset.createVariable("PS", "d", ("time",))  # dtype=double, dims=time
            dataset.createVariable("PTOP", "d", ("time",))  # dtype=double, dims=time

            # run the check
            self.cf._check_dimensionless_vertical_coordinate_1_7(
                dataset,
                "lev",
                deprecated_units,
                ret_val,
                dimless_vertical_coordinates_1_7,
            )

            # one should have failed, as no computed_standard_name is assigned
            score, out_of, messages = get_results(ret_val)
            assert score < out_of

            # this time, assign computed_standard_name
            ret_val = []
            dataset.variables["lev"].setncattr("computed_standard_name", "air_pressure")

            # run the check
            self.cf._check_dimensionless_vertical_coordinate_1_7(
                dataset,
                "lev",
                deprecated_units,
                ret_val,
                dimless_vertical_coordinates_1_7,
            )

            # computed_standard_name is assigned, should pass
            score, out_of, messages = get_results(ret_val)
            assert score == out_of

    def test_dimensionless_vertical(self):
        """
        Section 4.3.2 check, but for CF-1.7 implementation. With the refactor in
        place, these are more of integration tests, but kept here for simplicity.
        """
        # Check affirmative compliance
        dataset = self.load_dataset(STATIC_FILES["dimensionless"])
        dataset.variables["lev"] = MockVariable(dataset.variables["lev"])
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        dataset.variables["lev"].computed_standard_name = "air_pressure"
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        scored, out_of, messages = get_results(results)

        # all variables checked (2) pass
        assert len(results) == 3
        assert scored == out_of
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        dataset.variables["lev"].standard_name = "hybrid_sigma_pressure"
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        scored, out_of, messages = get_results(results)
        assert "Supplied CF standard_name 'hybrid_sigma_pressure' is not contained in the list of dimensionless vertical coordinates" in messages
        # revert to original valid CF standard_name
        dataset.variables["lev"].standard_name = "atmosphere_sigma_coordinate"
        # make one variable's computed_standard_name incorrect, one should fail
        dataset.variables["lev"].computed_standard_name = "definitely_not_right"
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)
        scored, out_of, messages = get_results(results)

        assert len(results) == 3
        assert scored < out_of
        assert all(r.name == "§4.3 Vertical Coordinate" for r in results)

        # TEST CONFORMANCE 4.3.3 REQUIRED
        del dataset.variables["lev"].formula_terms
        results = self.cf.check_dimensionless_vertical_coordinates(dataset)

        # FIXME: get_results messages variable doesn't return message here
        assert "Variable lev should have formula_terms attribute when computed_standard_name attribute is defined" in results[-1].msgs

    def test_check_attr_type(self):
        """
        Ensure the _check_attr_type method works as expected.
        """

        # create a temporary variable and test this only
        nc_obj = MockTimeSeries()
        nc_obj.createVariable("temperature", "d", ("time",))
        att_name = "test_att"
        _var = nc_obj.variables["temperature"]

        # first, test all valid checks show that it's valid
        _var.test_att = "my_attr_value"  # string
        attr_type = "S"
        result = self.cf._check_attr_type(att_name, attr_type, _var.test_att)
        assert result[0]

        _var.test_att = np.int8(1)
        attr_type = "N"
        assert self.cf._check_attr_type(att_name, attr_type, _var.test_att)[0]

        _var.test_att = np.float64(45)
        attr_type = "D"
        assert self.cf._check_attr_type(att_name, attr_type, _var.test_att, _var)[0]

        # check failures
        _var.test_att = "my_attr_value"
        attr_type = "N"  # should be numeric
        assert not self.cf._check_attr_type(att_name, attr_type, _var.test_att)[0]

        _var.test_att = np.int8(64)
        attr_type = "S"  # should be string
        assert not self.cf._check_attr_type(att_name, attr_type, _var.test_att)[0]

        nc_obj = MockTimeSeries()
        nc_obj.createVariable("temperature", "d", ("time",))
        nc_obj.variables["temperature"].setncattr("test_att", 45)
        _var = nc_obj.variables["temperature"]
        _var.test_att = np.int8(45)
        attr_type = "D"  # should match
        assert not (self.cf._check_attr_type(att_name, attr_type, _var.test_att, _var)[0])

    def test_check_grid_mapping_attr_condition(self):
        """
        Ensure the CF-1.7 implementation of _check_grid_mapping_attr_condition()
        works as expected.
        """

        # test good

        att_name = "horizontal_datum_name"
        att = "Monte Mario (Rome)"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "prime_meridian_name"
        att = "Athens"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "reference_ellipsoid_name"
        att = "Airy 1830"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "towgs84"
        att = np.array([0, 0, 0], dtype=np.float64)  # len 3
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "towgs84"
        att = np.array([0, 0, 0, 0, 0, 0], dtype=np.float64)  # len 6
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "towgs84"
        att = np.array([0, 0, 0, 0, 0, 0, 0], dtype=np.float64)  # len 7
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "geographic_crs_name"
        att = "NAD83(CSRS98)"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "geoid_name"
        att = "Mayotte 1950"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "geopotential_datum_name"
        att = "NAVD88"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        att_name = "projected_crs_name"
        att = "Anguilla 1957 / British West Indies Grid"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert res[0]

        # test bad

        att_name = "horizontal_datum_name"
        att = "bad"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "prime_meridian_name"
        att = "bad"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "reference_ellipsoid_name"
        att = "goofy goober"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "towgs84"
        att = np.array([0, 0, 0], dtype=np.int64)  # len 3, wrong dtype
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "towgs84"
        att = np.array([0, 0, 0, 0], dtype=np.int64)  # len 4
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "towgs84"
        att = np.float64(0)  # single value, right dtype
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "geographic_crs_name"
        att = "badbadbadbadbadnotinhere"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "geoid_name"
        att = "yooooooo"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "geopotential_datum_name"
        att = "NAVBAD BAD"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

        att_name = "projected_crs_name"
        att = "Teddy Bruschi"
        res = self.cf._check_grid_mapping_attr_condition(att, att_name)
        assert not res[0]

    def test_check_gmattr_existence_condition_geoid_name_geoptl_datum_name(self):
        # create mock dataset for test; create three variables, one as dimensionless

        # test good (either-or)
        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("geoid_name", "blah")
        res = self.cf._check_gmattr_existence_condition_geoid_name_geoptl_datum_name(
            dataset.variables["lev"],
        )
        assert res[0]
        dataset.close()

        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("geopotential_datum_name", "blah")
        res = self.cf._check_gmattr_existence_condition_geoid_name_geoptl_datum_name(
            dataset.variables["lev"],
        )
        assert res[0]
        dataset.close()

        # bad
        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("geopotential_datum_name", "blah")
        dataset.variables["lev"].setncattr("geoid_name", "blah")
        res = self.cf._check_gmattr_existence_condition_geoid_name_geoptl_datum_name(
            dataset.variables["lev"],
        )
        assert not res[0]
        dataset.close()

    def test_check_gmattr_existence_condition_ell_pmerid_hdatum(self):
        # test good (all)
        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("reference_ellipsoid_name", "blah")
        dataset.variables["lev"].setncattr("prime_meridian_name", "blah")
        dataset.variables["lev"].setncattr("horizontal_datum_name", "blah")
        res = self.cf._check_gmattr_existence_condition_ell_pmerid_hdatum(
            dataset.variables["lev"],
        )
        assert res[0]
        dataset.close()

        # test bad (not all)
        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("reference_ellipsoid_name", "blah")
        res = self.cf._check_gmattr_existence_condition_ell_pmerid_hdatum(
            dataset.variables["lev"],
        )
        assert not res[0]
        dataset.close()

        # test bad (not all)
        dataset = MockTimeSeries()
        dataset.createVariable("lev", "d")  # dtype=double, dims=1
        dataset.variables["lev"].setncattr("reference_ellipsoid_name", "blah")
        dataset.variables["lev"].setncattr("prime_meridian_name", "blah")
        res = self.cf._check_gmattr_existence_condition_ell_pmerid_hdatum(
            dataset.variables["lev"],
        )
        assert not res[0]
        dataset.close()

    def test_check_add_offset_scale_factor_type(self):
        dataset = MockTimeSeries()  # time lat lon depth
        temp = dataset.createVariable("temp", "d", dimensions=("time",))
        temp.setncattr("add_offset", 1.2)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, _ = get_results(r)
        assert score == out_of

        # set att bad (str)
        temp.setncattr("add_offset", "foo")
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        # messages should be non-empty for improper type
        assert "Variable temp and add_offset must be equivalent data types or temp must be of type byte, short, or int and add_offset must be float or double" in messages
        del temp.add_offset

        # check matching types between variables and attributes
        temp.setncattr("add_offset", 0.2)
        temp.setncattr("scale_factor", 1.1)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, _ = get_results(r)
        assert score == out_of

        temp.setncattr("scale_factor", np.uint32(5))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert score < out_of
        assert "When both scale_factor and add_offset are supplied for variable temp, they must have the same type" in messages

        # set good
        temp.setncattr("scale_factor", float(5))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, _ = get_results(r)
        assert score == out_of

        temp.setncattr("scale_factor", np.float64(5))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, _ = get_results(r)
        assert score == out_of

        # set same dtype
        dataset = MockTimeSeries()  # time lat lon depth
        temp = dataset.createVariable("temp", int, dimensions=("time",))
        temp.setncattr("scale_factor", 5)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert score == out_of

        # integer variable type (int8, int16, int32) compared against
        # floating point add_offset/scale_factor
        for var_bytes in ("1", "2", "4"):
            coarse_temp_name = f"coarse_temp_{var_bytes}"
            coarse_temp = dataset.createVariable(
                coarse_temp_name,
                f"i{var_bytes}",
                dimensions=("time",),
            )
            coarse_temp.setncattr("scale_factor", np.float32(23.0))
            coarse_temp.setncattr("add_offset", np.float64(-2.1))
            r = self.cf.check_add_offset_scale_factor_type(dataset)
            score, out_of, messages = get_results(r)
            # TEST CONFORMANCE 8.1 REQUIRED 1/3
            assert f"When both scale_factor and add_offset are supplied for variable coarse_temp_{var_bytes}, they must have the same type" in messages
            del dataset.variables[f"coarse_temp_{var_bytes}"]

        # TEST CONFORMANCE 8.1 RECOMMENDED 1/1
        int_mismatch_variable = dataset.createVariable(
            "mismatch",
            "i4",
            dimensions=("time",),
        )

        int_mismatch_variable.scale_factor = np.float32(1.2)
        int_mismatch_variable.add_offset = np.float32(0.2)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert score < out_of
        assert "When add_offset is of type float, the variable mismatch must not be an integer type" in messages
        assert "When scale_factor is of type float, the variable mismatch must not be an integer type" in messages


class TestCF1_8(BaseTestCase):
    def setup_method(self):
        self.cf = CF1_8Check()

    def test_groups(self):
        dataset = MockTimeSeries()
        # TEST CONFORMANCE 2.7 REQUIRED 1/4
        nonroot_group = dataset.createGroup("nonroot")
        nonroot_group.setncattr("Conventions", "CF-1.8")
        nonroot_group.setncattr("external_variables", "ext1")
        results = self.cf.check_groups(dataset)
        bad_msg_template = '§2.7.2 Attribute "{}" MAY ONLY be used in the root group and SHALL NOT be duplicated or overridden in child groups.'
        bad_messages = {bad_msg_template.format(attr_name) for attr_name in ["Conventions", "external_variables"]}
        assert bad_messages == set(results[0].msgs)

    def test_check_invalid_same_named_dimension_across_groups(self):
        """
        TEST CONFORMANCE 2.7.1 Scope REQUIRED 2/4
        """
        dataset = MockTimeSeries()

        # Group A defines its own dimension
        group_a = dataset.createGroup("A")
        group_a.createDimension("time", 10)
        # var_a = group_a.createVariable("temperature", "f4", ("time",)) # assigned but never used

        # Group B defines a separate dimension with the same name
        group_b = dataset.createGroup("B")
        group_b.createDimension("time", 10)

        results = self.cf.check_invalid_same_named_dimension_across_groups(dataset)

        result_dict = {result.name: result for result in results}
        result = result_dict["§2.7.1. Scope"]
        assert result.msgs == [
            "Dimensions with the same name must be the same object (ID).",
        ]

    def test_check_coordinates_with_paths(self):
        """
        TEST CONFORMANCE 2.7.1 Scope REQUIRED 4/4
        """
        dataset = self.load_dataset(STATIC_FILES["lateral_search_example"])
        results = self.cf.check_coordinates_with_paths(dataset)

        result_msgs_list = [result.msgs for result in results]
        assert result_msgs_list == [
            [
                "/region1/subgroup1/temperature: 'lat' not found in group or ancestors. It is likely a lateral search, which is discouraged",
            ],
            [],
        ]

    def test_point_geometry_simple(self):
        dataset = MockTimeSeries()
        dataset.createDimension("instance", 1)
        fake_data = dataset.createVariable(
            "someData",
            "f8",
            (
                "instance",
                "time",
            ),
        )
        fake_data.geometry = "geometry"
        x = dataset.createVariable("x", "f8", ())
        y = dataset.createVariable("y", "f8", ())
        geom_var = dataset.createVariable("geometry", "i4", ())
        geom_var.geometry_type = "point"
        geom_var.node_coordinates = "x y"
        x[:] = 1
        y[:] = 1
        self.cf.check_geometry(dataset)

    @pytest.fixture
    def geometry_ds(self):
        dataset = MockTimeSeries()
        dataset.createDimension("point_count", 11)
        dataset.createDimension("instance", 2)

        # Create dimensions for node_count, part_node_count, and interior_ring
        dataset.createDimension("node_count_dim", 2)
        dataset.createDimension("part_node_count_dim", 4)
        dataset.createDimension("interior_ring_dim", 4)

        # Create data variables
        fake_data = dataset.createVariable("someData", "f8", ("instance", "time"))
        fake_data.geometry = "geometry"
        x = dataset.createVariable("x", "f8", ("point_count", "instance"))
        y = dataset.createVariable("y", "f8", ("point_count",))
        z = dataset.createVariable("z", "f8", ("instance",))
        w = dataset.createVariable("w", "f8", ("point_count",))
        x.axis = "X"
        y.axis = "X"
        y.nodes = "z"
        z.axis = "Z"
        w.standard_name = "wlongitude"

        # Create geometry metadata variables
        node_count = dataset.createVariable("node_count", "i4", ("node_count_dim",))
        part_node_count = dataset.createVariable(
            "part_node_count",
            "i4",
            ("part_node_count_dim",),
        )
        interior_ring = dataset.createVariable(
            "interior_ring",
            "i4",
            ("interior_ring_dim",),
        )

        # Create geometry variable and assign references
        geom_var = dataset.createVariable("geometry", "i4", ())
        geom_var.node_count = "node_count"
        geom_var.part_node_count = "part_node_count"
        geom_var.interior_ring = "interior_ring"

        node_count[:] = [9, 2]  # node_count
        part_node_count[:] = [2, 2, 2, 2]  # part_node_count
        interior_ring[:] = [0, 1, 0, 0]  # interior_ring

        return dataset

    # TEST CONFORMANCE 7.5 REQUIRED 10/20
    @pytest.mark.parametrize(
        "geom_grid_mapping,geom_coordinates,geom_geometry_type,geom_node_coordinates,geom_node_count,geom_part_node_count,geom_interior_ring,expected_msg",
        [
            (
                None,  # grid_mapping
                None,  # coordinates
                "ipoint",  # invalid geometry_type
                None,  # node_coordinates
                None,
                None,
                None,  # node_count, part_node_count,interior_ring
                [
                    "geometry_type on geometry must be 'point', 'line', or 'polygon'",
                ],  # expected_msg
            ),
            (
                "datum1",
                None,
                "point",
                None,
                None,
                None,
                None,
                [
                    "Geometry variable geometry has attribute grid_mapping which is either not present or does not have the same value as the referring parent variable someData",
                    'Could not find required attribute "node_coordinates" in geometry variable "geometry"',
                ],
            ),
            (
                None,
                "lat lon",
                "point",
                (3, 2),
                None,
                None,
                None,
                [
                    "Geometry variable geometry has attribute coordinates which is either not present or is not a subset of the coordinates attribute of the referring parent variable someData",
                    'Attribute node_coordinates in geometry variable "geometry" must be a string',
                ],
            ),
            (
                "datum2",
                "lat lon",
                "point",
                "w n",
                None,
                None,
                None,
                [
                    "Geometry variable geometry has attribute coordinates which is either not present or is not a subset of the coordinates attribute of the referring parent variable someData",
                    "Geometry variable geometry has attribute grid_mapping which is either not present or does not have the same value as the referring parent variable someData",
                    "The following referenced node coordinate variables for geometry variable geometry were not found: ['n']",
                ],
            ),
            (
                "datum",
                "lat lon w",
                "point",
                "x y z",
                None,
                None,
                None,
                [
                    "Geometry variable geometry has attribute coordinates which is either not present or is not a subset of the coordinates attribute of the referring parent variable someData",
                    "Geometry variable geometry has attribute grid_mapping which is either not present or does not have the same value as the referring parent variable someData",
                    "Node coordinate var 'x' must have exactly one dimension",
                    "Node coordinate var 'z' must share the same single dimension",
                    "Duplicate axis values among node coord vars: ['X', 'X', 'Z']",
                    "part_node_count variable part_node_count must have the same single dimension as interior ring variable interior_ring",
                    "For a point geometry, coordinate variables must be the same length as node_count defined, or must be length 1 if node_count is not set",
                ],
            ),
            (
                "datum",
                "lat lon",
                "point",
                "x y w",
                None,
                None,
                None,
                [
                    "Geometry variable geometry has attribute coordinates which is either not present or is not a subset of the coordinates attribute of the referring parent variable someData",
                    "Geometry variable geometry has attribute grid_mapping which is either not present or does not have the same value as the referring parent variable someData",
                    "Node coordinate var 'x' must have exactly one dimension",
                    "Parent variable 'someData' does not include geometry dimension 'point_count' used in geometry variable 'geometry'",
                    "Missing axis attribute on node coord vars: ['w']",
                    "Duplicate axis values among node coord vars: ['X', 'X']",
                    "'nodes' attr on y must point to one of the node coordinate vars",
                    "part_node_count variable part_node_count must have the same single dimension as interior ring variable interior_ring",
                    "For a point geometry, coordinate variables must be the same length as node_count defined, or must be length 1 if node_count is not set",
                ],
            ),
            (
                "datum",
                "lat lon",
                "line",
                "y w",  # x removed bcs it has more than one dim
                [9, 2],  # node_count
                [2, 2, 2, 2],  # part_node_count
                [0, 1, 0, 0],  # interior_ring
                [
                    "Geometry variable geometry has attribute coordinates which is either not present or is not a subset of the coordinates attribute of the referring parent variable someData",
                    "Geometry variable geometry has attribute grid_mapping which is either not present or does not have the same value as the referring parent variable someData",
                    "Parent variable 'someData' does not include geometry dimension 'point_count' used in geometry variable 'geometry'",
                    "Missing axis attribute on node coord vars: ['w']",
                    "'nodes' attr on y must point to one of the node coordinate vars",
                    "Sum mismatch: node_count = 11, part_node_count = 8part_node_count variable part_node_count must have the same single dimension as interior ring variable interior_ring",
                ],
            ),
        ],
    )
    def test_coordinate_grid_mapping_geometry_ds_pass(
        self,
        geometry_ds,
        geom_grid_mapping,
        geom_coordinates,
        geom_geometry_type,
        geom_node_coordinates,
        geom_node_count,
        geom_part_node_count,
        geom_interior_ring,
        expected_msg,
    ):
        # Set up geometry_ds as needed
        geom_gm_none = geom_grid_mapping is None
        if not geom_gm_none:
            geometry_ds.variables["geometry"].grid_mapping = geom_grid_mapping

        geom_coords_none = geom_coordinates is None
        if not geom_coords_none:
            geometry_ds.variables["geometry"].coordinates = geom_coordinates

        geom_geometry_type_none = geom_geometry_type is None
        if not geom_geometry_type_none:
            geometry_ds.variables["geometry"].geometry_type = geom_geometry_type

        geom_node_coordinates_none = geom_node_coordinates is None
        if not geom_node_coordinates_none:
            geometry_ds.variables["geometry"].node_coordinates = geom_node_coordinates

        geom_node_count_none = geom_node_count is None
        if not geom_node_count_none:
            geometry_ds.variables["node_count"][:] = geom_node_count

        geom_part_node_count_none = geom_part_node_count is None
        if not geom_part_node_count_none:
            geometry_ds.variables["part_node_count"][:] = geom_part_node_count

        geom_interior_ring_none = geom_interior_ring is None
        if not geom_interior_ring_none:
            geometry_ds.variables["interior_ring"][:] = geom_interior_ring

        results = self.cf.check_geometry(geometry_ds)
        actual_msgs = results[0].msgs
        for ind_msg in range(len(expected_msg) - 1):
            assert expected_msg[ind_msg] in actual_msgs

    def test_point_geometry_multiple(self):
        dataset = MockTimeSeries()
        dataset.createDimension("point_count", 3)
        dataset.createDimension("instance", 1)
        fake_data = dataset.createVariable(
            "someData",
            "f8",
            ("instance", "time"),
        )
        fake_data.geometry = "geometry"
        x = dataset.createVariable("x", "f8", ("point_count",))
        y = dataset.createVariable("y", "f8", ("point_count",))
        geom_var = dataset.createVariable("geometry", "i4", ())
        geom_var.geometry_type = "point"
        geom_var.node_coordinates = "x y"
        x[:] = np.array([10, 20, 30])
        y[:] = np.array([30, 35, 21])

        results = self.cf.check_geometry(dataset)
        assert results[0].value[0] < results[0].value[1]
        assert results[0].msgs == [
            "Parent variable 'someData' does not include geometry dimension 'point_count' used in geometry variable 'geometry'",
            "Missing axis attribute on node coord vars: ['x', 'y']",
        ]

        dataset.createDimension("point_count_2", 2)
        # can't recreate y, even with del issued first
        y2 = dataset.createVariable("y2", "f8", ("point_count_2",))
        geom_var.node_coordinates = "x y2"
        y2[:] = np.array([30, 35])

        results = self.cf.check_geometry(dataset)
        assert results[0].value[0] < results[0].value[1]
        assert results[0].msgs == [
            "Node coordinate var 'y2' must share the same single dimension",
            "Missing axis attribute on node coord vars: ['x', 'y2']",
            "For a point geometry, coordinate variables must be the same length as node_count defined, or must be length 1 if node_count is not set",
        ]

    def test_line_geometry(self):
        dataset = self.load_dataset(STATIC_FILES["line_geometry"])
        self.cf.check_geometry(dataset)

    def test_polygon_geometry(self):
        dataset = self.load_dataset(STATIC_FILES["polygon_geometry"])
        self.cf.check_geometry(dataset)
        dataset.variables["interior_ring"] = MockVariable(
            dataset.variables["interior_ring"],
        )
        # Flip sign indicator for interior rings.  Should cause failure
        flip_ring_bits = (dataset.variables["interior_ring"][:] == 0).astype(int)
        dataset.variables["interior_ring"][:] = flip_ring_bits
        results = self.cf.check_geometry(dataset)
        # There should be messages regarding improper polygon order
        assert results[0].value[0] > results[0].value[1]
        assert results[0].msgs
        # TEST CONFORMANCE 7.5 REQUIRED 18/20
        dataset.variables["geometry_container"] = MockVariable(
            dataset.variables["geometry_container"],
        )
        del dataset.variables["geometry_container"].part_node_count
        results = self.cf.check_geometry(dataset)
        assert "For geometry variable 'geometry_container' which defines the interior_ring attribute, the part_node_count attribute must also be present" in results[0].msgs
        dataset.close()
        # TEST CONFORMANCE 7.5 REQUIRED 20/20
        # part_node_count and interior_ring variables should have the same dimensions
        # need diskless, no persist to make modifications to file without writing to file
        # to file upon close
        dataset = Dataset(
            STATIC_FILES["polygon_geometry"],
            "a",
            diskless=True,
            persist=False,
        )
        # we switch to another variable here to avoid name clashes
        dataset.variables["geometry_container"].part_node_count = "part_node_count_bad"
        dataset.createVariable("part_node_count_bad", "i4", ("time",))
        results = self.cf.check_geometry(dataset)
        assert "part_node_count variable part_node_count_bad must have the same single dimension as interior ring variable interior_ring" in results[0].msgs
        dataset.close()

    def test_bad_lsid(self):
        """
        Tests malformed and nonexistent LSIDs
        """
        dataset = MockTimeSeries()
        # TODO: handle scalar dimension
        dataset.createDimension("taxon", 1)
        abundance = dataset.createVariable("abundance", "f8", ("time",))
        abundance.standard_name = "number_concentration_of_biological_taxon_in_sea_water"
        abundance.units = "m-3"
        abundance.coordinates = "taxon_name taxon_lsid"
        taxon_name = dataset.createVariable("taxon_name", str, ("taxon",))
        taxon_name.standard_name = "biological_taxon_name"
        taxon_lsid = dataset.createVariable("taxon_lsid", str, ("taxon",))
        taxon_lsid.standard_name = "biological_taxon_lsid"
        taxon_name[0] = "Esox lucius"
        taxon_lsid[0] = "urn:lsid:itis.gov:itis_tsn:99999999999"
        with requests_mock.Mocker() as m:
            # bad ID
            taxon_lsid[0] = "99999999999"
            m.get(
                "https://www.lsid.info/urn:lsid:marinespecies.org:taxname:99999999999",
                status_code=400,
                text="<html><head><title>400 Bad Request</head><body><h1>Bad Request</h1><p>Unknown LSID</p></body></html>",
            )
            results = self.cf.check_taxa(dataset)
            assert len(results) == 1
            messages = results[0].msgs
            assert results[0].value[0] < results[0].value[1]
            assert len(messages) == 1
            taxon_lsid[0] = "https://www.lsid.info/urn:lsid:marinespecies.org:taxname:99999999999"
            results = self.cf.check_taxa(dataset)
            assert messages[0].startswith(
                "Taxon id must match one of the following forms:",
            )
            assert results[0].value[0] < results[0].value[1]

    def test_taxonomy_data_worms_valid(self):
        """
        Tests taxonomy data with a mocked pyworms call
        """
        with requests_mock.Mocker() as m:
            # assume LSID lookups for WoRMS return valid HTTP status code
            m.get(
                re.compile(
                    r"^https://www.lsid.info/urn:lsid:marinespecies.org:taxname:\d+$",
                ),
            )
            response_1 = json.dumps(
                {
                    "AphiaID": 104464,
                    "url": "http://www.marinespecies.org/aphia.php?p=taxdetails&id=104464",
                    "scientificname": "Calanus finmarchicus",
                    "authority": "(Gunnerus, 1770)",
                    "status": "accepted",
                    "unacceptreason": None,
                    "taxonRankID": 220,
                    "rank": "Species",
                    "valid_AphiaID": 104464,
                    "valid_name": "Calanus finmarchicus",
                    "valid_authority": "(Gunnerus, 1770)",
                    "parentNameUsageID": 104152,
                    "kingdom": "Animalia",
                    "phylum": "Arthropoda",
                    "class": "Hexanauplia",
                    "order": "Calanoida",
                    "family": "Calanidae",
                    "genus": "Calanus",
                    "citation": "Walter, T.C.; Boxshall, G. (2021). World of Copepods Database. Calanus finmarchicus (Gunnerus, 1770). Accessed through: World Register of Marine Species at: http://www.marinespecies.org/aphia.php?p=taxdetails&id=104464 on 2021-11-11",
                    "lsid": "urn:lsid:marinespecies.org:taxname:104464",
                    "isMarine": 1,
                    "isBrackish": 0,
                    "isFreshwater": 0,
                    "isTerrestrial": 0,
                    "isExtinct": None,
                    "match_type": "exact",
                    "modified": "2020-10-06T15:25:25.040Z",
                },
            )
            m.get(
                "http://www.marinespecies.org/rest/AphiaRecordByAphiaID/104464",
                text=response_1,
            )
            response_2 = json.dumps(
                {
                    "AphiaID": 104466,
                    "url": "http://www.marinespecies.org/aphia.php?p=taxdetails&id=104466",
                    "scientificname": "Calanus helgolandicus",
                    "authority": "(Claus, 1863)",
                    "status": "accepted",
                    "unacceptreason": None,
                    "taxonRankID": 220,
                    "rank": "Species",
                    "valid_AphiaID": 104466,
                    "valid_name": "Calanus helgolandicus",
                    "valid_authority": "(Claus, 1863)",
                    "parentNameUsageID": 104152,
                    "kingdom": "Animalia",
                    "phylum": "Arthropoda",
                    "class": "Hexanauplia",
                    "order": "Calanoida",
                    "family": "Calanidae",
                    "genus": "Calanus",
                    "citation": "Walter, T.C.; Boxshall, G. (2021). World of Copepods Database. Calanus helgolandicus (Claus, 1863). Accessed through: World Register of Marine Species at: http://www.marinespecies.org/aphia.php?p=taxdetails&id=104466 on 2021-11-11",
                    "lsid": "urn:lsid:marinespecies.org:taxname:104466",
                    "isMarine": 1,
                    "isBrackish": 0,
                    "isFreshwater": 0,
                    "isTerrestrial": 0,
                    "isExtinct": None,
                    "match_type": "exact",
                    "modified": "2004-12-21T15:54:05Z",
                },
            )
            m.get(
                "http://www.marinespecies.org/rest/AphiaRecordByAphiaID/104466",
                text=response_2,
            )
            dataset = self.load_dataset(STATIC_FILES["taxonomy_example"])

            results = self.cf.check_taxa(dataset)
            assert len(results) == 1
            assert results[0].value[0] == results[0].value[1]

    def test_taxonomy_data_itis_valid(self):
        """
        Tests taxonomy data with a mocked ITIS call
        """
        dataset = MockTimeSeries()
        # TODO: handle scalar dimension
        dataset.createDimension("taxon", 1)
        abundance = dataset.createVariable("abundance", "f8", ("time",))
        abundance.standard_name = "number_concentration_of_biological_taxon_in_sea_water"
        abundance.units = "m-3"
        abundance.coordinates = "taxon_name taxon_lsid"
        taxon_name = dataset.createVariable("taxon_name", str, ("taxon",))
        taxon_name.standard_name = "biological_taxon_name"
        taxon_lsid = dataset.createVariable("taxon_lsid", str, ("taxon",))
        taxon_lsid.standard_name = "biological_taxon_lsid"
        taxon_name[0] = "Esox lucius"
        taxon_lsid[0] = "urn:lsid:itis.gov:itis_tsn:162139"

        with requests_mock.Mocker() as m:
            m.get(re.compile(r"^https://www.lsid.info/urn:lsid:itis.gov:itis_tsn:\d+$"))
            response = r"""{"acceptedNameList":{"acceptedNames":[null],"class":"gov.usgs.itis.itis_service.data.SvcAcceptedNameList","tsn":"162139"},"class":"gov.usgs.itis.itis_service.data.SvcFullRecord","commentList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonCommentList","comments":[null],"tsn":"162139"},"commonNameList":{"class":"gov.usgs.itis.itis_service.data.SvcCommonNameList","commonNames":[{"class":"gov.usgs.itis.itis_service.data.SvcCommonName","commonName":"northern pike","language":"English","tsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcCommonName","commonName":"grand brochet","language":"French","tsn":"162139"}],"tsn":"162139"},"completenessRating":{"class":"gov.usgs.itis.itis_service.data.SvcGlobalSpeciesCompleteness","completeness":"","rankId":220,"tsn":"162139"},"coreMetadata":{"class":"gov.usgs.itis.itis_service.data.SvcCoreMetadata","credRating":"TWG standards met","rankId":220,"taxonCoverage":"","taxonCurrency":"","taxonUsageRating":"valid","tsn":"162139","unacceptReason":""},"credibilityRating":{"class":"gov.usgs.itis.itis_service.data.SvcCredibilityData","credRating":"TWG standards met","tsn":"162139"},"currencyRating":{"class":"gov.usgs.itis.itis_service.data.SvcCurrencyData","rankId":220,"taxonCurrency":"","tsn":"162139"},"dateData":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonDateData","initialTimeStamp":"1996-06-13 14:51:08.0","tsn":"162139","updateDate":"2004-01-22"},"expertList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonExpertList","experts":[{"class":"gov.usgs.itis.itis_service.data.SvcTaxonExpert","comment":"Research Curator of Fishes, North Carolina State Museum of Natural Sciences, Research Laboratory, 4301 Reedy Creek Rd., Raleigh, NC, 27607, USA","expert":"Wayne C. Starnes","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"}],"updateDate":"2004-02-23"}],"tsn":"162139"},"geographicDivisionList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonGeoDivisionList","geoDivisions":[{"class":"gov.usgs.itis.itis_service.data.SvcTaxonGeoDivision","geographicValue":"North America","updateDate":"1998-09-14"}],"tsn":"162139"},"hierarchyUp":{"author":null,"class":"gov.usgs.itis.itis_service.data.SvcHierarchyRecord","parentName":"Esox","parentTsn":"162138","rankName":"Species","taxonName":"Esox lucius","tsn":"162139"},"jurisdictionalOriginList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonJurisdictionalOriginList","jurisdictionalOrigins":[{"class":"gov.usgs.itis.itis_service.data.SvcTaxonJurisdictionalOrigin","jurisdictionValue":"Alaska","origin":"Native","updateDate":"2004-01-22"},{"class":"gov.usgs.itis.itis_service.data.SvcTaxonJurisdictionalOrigin","jurisdictionValue":"Canada","origin":"Native","updateDate":"2004-01-22"},{"class":"gov.usgs.itis.itis_service.data.SvcTaxonJurisdictionalOrigin","jurisdictionValue":"Continental US","origin":"Native & Introduced","updateDate":"2004-01-22"}],"tsn":"162139"},"kingdom":{"class":"gov.usgs.itis.itis_service.data.SvcKingdomInfo","kingdomId":"5","kingdomName":"Animalia  ","tsn":"162139"},"otherSourceList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonOtherSourceList","otherSources":[{"acquisitionDate":"2003-03-17","class":"gov.usgs.itis.itis_service.data.SvcTaxonOtherSource","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"}],"source":"Catalog of Fishes, 17-Mar-2003","sourceComment":"http://www.calacademy.org/research/ichthyology/catalog/","sourceType":"website","updateDate":"2004-02-11","version":"13-Mar-03"},{"acquisitionDate":"1996-07-29","class":"gov.usgs.itis.itis_service.data.SvcTaxonOtherSource","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"}],"source":"NODC Taxonomic Code","sourceComment":"","sourceType":"database","updateDate":"2010-01-14","version":"8.0"},{"acquisitionDate":"2003-05-06","class":"gov.usgs.itis.itis_service.data.SvcTaxonOtherSource","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"northern pike","refLanguage":"English","referredTsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"grand brochet","refLanguage":"French","referredTsn":"162139"}],"source":"<a href=\"http://www.menv.gouv.qc.ca/biodiversite/centre.htm\">CDP","sourceComment":"","sourceType":"database","updateDate":"2003-05-08","version":"1999"}],"tsn":"162139"},"parentTSN":{"class":"gov.usgs.itis.itis_service.data.SvcParentTsn","parentTsn":"162138","tsn":"162139"},"publicationList":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonPublicationList","publications":[{"actualPubDate":"2004-07-01","class":"gov.usgs.itis.itis_service.data.SvcTaxonPublication","isbn":"1-888569-61-1","issn":"0097-0638","listedPubDate":"2004-01-01","pages":"ix + 386","pubComment":"Full author list: Nelson, Joseph S., Edwin J. Crossman, H�ctor Espinosa-P�rez, Lloyd T. Findley, Carter R. Gilbert, Robert N. Lea, and James D. Williams","pubName":"American Fisheries Society Special Publication, no. 29","pubPlace":"Bethesda, Maryland, USA","publisher":"American Fisheries Society","referenceAuthor":"Nelson, Joseph S., Edwin J. Crossman, H. Espinosa-P�rez, L. T. Findley, C. R. Gilbert, et al., eds.","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"grand brochet","refLanguage":"French","referredTsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"northern pike","refLanguage":"English","referredTsn":"162139"}],"title":"Common and scientific names of fishes from the United States, Canada, and Mexico, Sixth Edition","updateDate":"2021-10-27"},{"actualPubDate":"2003-12-31","class":"gov.usgs.itis.itis_service.data.SvcTaxonPublication","isbn":"","issn":"","listedPubDate":"2003-12-31","pages":"","pubComment":"As-yet (2003) unpublished manuscript from 1998","pubName":"Checklist of Vertebrates of the United States, the U.S. Territories, and Canada","pubPlace":"","publisher":"","referenceAuthor":"Banks, R. C., R. W. McDiarmid, A. L. Gardner, and W. C. Starnes","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"}],"title":"","updateDate":"2021-08-26"},{"actualPubDate":"1980-01-01","class":"gov.usgs.itis.itis_service.data.SvcTaxonPublication","isbn":"","issn":"0097-0638","listedPubDate":"1980-01-01","pages":"174","pubComment":"","pubName":"American Fisheries Society Special Publication, no. 12","pubPlace":"Bethesda, Maryland, USA","publisher":"American Fisheries Society","referenceAuthor":"Robins, Richard C., Reeve M. Bailey, Carl E. Bond, James R. Brooker, Ernest A. Lachner, et al.","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"},{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"northern pike","refLanguage":"English","referredTsn":"162139"}],"title":"A List of Common and Scientific Names of Fishes from the United States and Canada, Fourth Edition","updateDate":"2021-10-27"},{"actualPubDate":"1991-01-01","class":"gov.usgs.itis.itis_service.data.SvcTaxonPublication","isbn":"0-913235-70-9","issn":"0097-0638","listedPubDate":"1991-01-01","pages":"183","pubComment":"","pubName":"American Fisheries Society Special Publication, no. 20","pubPlace":"Bethesda, Maryland, USA","publisher":"American Fisheries Society","referenceAuthor":"Robins, Richard C., Reeve M. Bailey, Carl E. Bond, James R. Brooker, Ernest A. Lachner, et al.","referenceFor":[{"class":"gov.usgs.itis.itis_service.data.SvcReferenceForElement","name":"Esox lucius","refLanguage":null,"referredTsn":"162139"}],"title":"Common and Scientific Names of Fishes from the United States and Canada, Fifth Edition","updateDate":"2021-10-27"}],"tsn":"162139"},"scientificName":{"author":"Linnaeus, 1758","class":"gov.usgs.itis.itis_service.data.SvcScientificName","combinedName":"Esox lucius","kingdom":null,"tsn":"162139","unitInd1":null,"unitInd2":null,"unitInd3":null,"unitInd4":null,"unitName1":"Esox                               ","unitName2":"lucius","unitName3":null,"unitName4":null},"synonymList":{"class":"gov.usgs.itis.itis_service.data.SvcSynonymNameList","synonyms":[null],"tsn":"162139"},"taxRank":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonRankInfo","kingdomId":"5","kingdomName":"Animalia  ","rankId":"220","rankName":"Species        ","tsn":"162139"},"taxonAuthor":{"authorship":"Linnaeus, 1758","class":"gov.usgs.itis.itis_service.data.SvcTaxonAuthorship","tsn":"162139","updateDate":"2004-04-09"},"tsn":"162139","unacceptReason":{"class":"gov.usgs.itis.itis_service.data.SvcUnacceptData","tsn":"162139","unacceptReason":null},"usage":{"class":"gov.usgs.itis.itis_service.data.SvcTaxonUsageData","taxonUsageRating":"valid","tsn":"162139"}}"""
            m.get(
                "https://www.itis.gov/ITISWebService/jsonservice/getFullRecordFromTSN?tsn=162139",
                text=response,
            )

            results = self.cf.check_taxa(dataset)

            assert len(results) == 1
            assert results[0].value[0] == results[0].value[1]

            # try non-matching name
            taxon_name[0] = "Morone saxitilis"
            results = self.cf.check_taxa(dataset)
            result = results[0]
            assert result.msgs == [
                "Supplied taxon name and ITIS scientific name do not match. Supplied taxon name is 'Morone saxitilis', ITIS scientific name for TSN 162139 is 'Esox lucius.'",
            ]

    def test_taxonomy_skip_lsid(self):
        """
        Tests that nodata/unset LSID values are skipped for validation
        """
        dataset = MockTimeSeries()
        # TODO: handle scalar dimension
        dataset.createDimension("taxon", 1)
        abundance = dataset.createVariable("abundance", "f8", ("time",))
        abundance.standard_name = "number_concentration_of_biological_taxon_in_sea_water"
        abundance.units = "m-3"
        abundance.coordinates = "taxon_name taxon_lsid"
        taxon_name = dataset.createVariable("taxon_name", str, ("taxon",))
        taxon_name.standard_name = "biological_taxon_name"
        taxon_lsid = dataset.createVariable("taxon_lsid", str, ("taxon",))
        taxon_lsid.standard_name = "biological_taxon_lsid"
        # This would fail if checked against an LSID or even for binomial
        # nomenclature, obviously.
        taxon_name[0] = "No check"
        results = self.cf.check_taxa(dataset)
        assert len(results[0].msgs) == 0
        assert results[0].value[0] == results[0].value[1]

        dataset = MockTimeSeries()
        # TODO: handle scalar dimension?
        dataset.createDimension("string80", 80)
        dataset.createDimension("taxon", 1)
        abundance = dataset.createVariable("abundance", "f8", ("time",))
        abundance.standard_name = "number_concentration_of_biological_taxon_in_sea_water"
        abundance.units = "m-3"
        abundance.coordinates = "taxon_name taxon_lsid"
        taxon_name = dataset.createVariable("taxon_name", "S1", ("taxon", "string80"))
        taxon_name.standard_name = "biological_taxon_name"
        taxon_lsid = dataset.createVariable("taxon_lsid", "S1", ("taxon", "string80"))
        taxon_lsid.standard_name = "biological_taxon_lsid"
        fake_str = "No check"
        taxon_name[0] = stringtoarr(fake_str, 80)
        results = self.cf.check_taxa(dataset)
        assert len(results[0].msgs) == 0
        assert results[0].value[0] == results[0].value[1]


class TestCF1_9(BaseTestCase):
    def setup_method(self):
        self.cf = CF1_9Check()

    def test_check_data_types(self):
        """Check the signed and unsigned int datatypes for variables in CF 1.9"""
        dataset = MockTimeSeries()
        for bytes_count in [1, 2, 4, 8]:
            for signed_type in ["i", "u"]:
                dataset.createVariable(
                    f"var_{bytes_count}_{signed_type}bytes",
                    f"{signed_type}{bytes_count}",
                    (),
                )

        result = self.cf.check_data_types(dataset)
        assert result.value[0] == result.value[1]

    def test_time_variable_over_sixty_seconds(self):
        dataset = MockTimeSeries()
        # TEST CF CONFORMANCE 4.4 REQUIRED
        dataset.variables["time"].units = "months since 0-1-1 23:00:60"
        results = self.cf.check_time_coordinate(dataset)
        scored, out_of, messages = get_results(results)
        assert 'Time coordinate variable "time" must have units with seconds less than 60' in messages
        # For data with no seconds, we skip the less than sixty seconds
        # check because that component is not present
        dataset.variables["time"].units = "seconds since 2000-1-1 00:00"
        results = self.cf.check_time_coordinate(dataset)
        scored, out_of, messages = get_results(results)
        assert scored == out_of

    def test_time_variable_has_calendar(self):
        self.cf = CF1_9Check()
        # TEST CONFORMANCE 4.4.1 RECOMMENDED CF 1.9
        dataset = MockTimeSeries()
        del dataset.variables["time"].calendar
        results = self.cf.check_time_coordinate_variable_has_calendar(dataset)
        scored, out_of, messages = get_results(results)
        assert 'Time coordinate variable "time" should have a string valued attribute "calendar"' in messages
        # FIXME: NetCDF files shouldn't normally be modified so we can usually
        # depend on cached results. Here we need to recreate the checker
        # instance in order to not have previous results included pass condition
        dataset.variables["time"].calendar = "standard"
        results = self.cf.check_calendar(dataset)
        # no time coordinate present, i.e. there is no time variable name with
        # the same name as the time dimension name.
        self.cf = CF1_9Check()
        # need to manually construct the netCDF object here --
        # get_variables_by_attributes appears to be interfering here
        dataset = MockNetCDF()
        dataset.createDimension("time", 500)
        dataset.createVariable("time2", "f8", ("time",))
        dataset.variables["time2"].standard_name = "time"
        dataset.variables["time2"].units = "seconds since 1970-01-01 00:00:00"
        dataset.variables["time2"].axis = "T"
        results = self.cf.check_calendar(dataset)
        # results array should be empty as no time coordinate variable detected
        assert not results

        # TEST CONFORMANCE 4.4.1
        dataset = MockTimeSeries()
        dataset.variables["time"].units = "months since 0-1-1 23:00:60"
        results = self.cf.check_calendar(dataset)
        scored, out_of, messages = get_results(results)

        # test greater than or equal to one zero year for Julian and Gregorian
        # calendars
        dataset = MockTimeSeries()
        dataset.variables["time"].units = "seconds since 0-01-01 00:00:00"
        for calendar_name in ("standard", "julian", "gregorian"):
            dataset.variables["time"].calendar = calendar_name
            results = self.cf.check_time_coordinate_variable_has_calendar(dataset)
            scored, out_of, messages = get_results(results)
            assert (
                'For time variable "time", when using the Gregorian or Julian '
                "calendars, the use of year zero is not recommended. "
                "Furthermore, the use of year zero to signify a climatological "
                "variable as in COARDS is deprecated in CF." in messages
            )

        # test less than year zero for Julian and Gregorian, which should fail
        dataset = MockTimeSeries()
        dataset.variables["time"].units = "seconds since -1-12-31 23:59:59"
        for calendar_name in ("standard", "julian", "gregorian"):
            dataset.variables["time"].calendar = calendar_name
            results = self.cf.check_time_coordinate_variable_has_calendar(dataset)
            scored, out_of, messages = get_results(results)
            assert 'For time variable "time", when using the Gregorian or Julian calendars, negative years are not allowed.' in messages

    def test_domain(self):
        dataset = MockTimeSeries()
        domain_var = dataset.createVariable("domain", "c", ())
        domain_var.long_name = "Domain variable"
        domain_var.coordinates = "lon lat depth"
        domain_var.setncattr("dimensions", "time")
        results = self.cf.check_domain_variables(dataset)
        assert results[0].value[0] == results[0].value[1]
        assert not results[0].msgs

        # missing long_name attribute
        del domain_var.long_name
        results = self.cf.check_domain_variables(dataset)
        assert results[0].value[0] != results[0].value[1]
        assert results[0].msgs
        assert results[0].msgs[0] == "For domain variable domain it is recommended that attribute long_name be present and a string"

        # bad coordinates variable
        domain_var.coordinates = "lon lat depth xyxz abc"
        domain_var.long_name = "Domain variable"
        results = self.cf.check_domain_variables(dataset)
        assert results[0].value[0] != results[0].value[1]
        assert results[0].msgs[0] == "Could not find the following variables referenced in coordinates attribute from domain variable domain: xyxz, abc"
        # TEST CONFORMANCE 5.8 REQUIRED 4/4
        # check reference cell measures
        domain_var.cell_measures = "volume: cube"
        domain_var.coordinates = "lon lat depth"
        # reset to good domain var coordinates
        dataset.createDimension("lon", 20)
        dataset.createDimension("lat", 20)
        dataset.createDimension("depth", 20)
        domain_var.setncattr("dimensions", "lon lat depth")
        dataset.createVariable("cube", "f8", ("lon", "lat", "depth"))
        # OK, coordinates in cell_measures are subset of coordinates of
        # referring domain variable's coordinates attribute
        results = self.cf.check_domain_variables(dataset)
        assert not results[0].msgs
        # failing example, coordinates for cell_measures variable are no longer subset
        # "time" dimension named in domain variable not in dataset dimensions
        domain_var.cell_measures = "volume: cube_bad"
        dataset.createVariable("cube_bad", "f8", ("lon", "lat", "depth", "time"))
        results = self.cf.check_domain_variables(dataset)
        assert "Variables named in the cell_measures attributes must have dimensions with values that are a subset of the referring domain variable's dimensions attribute" in results[0].msgs
        del dataset
        dataset = MockTimeSeries()
        # domain should be dimensionless in terms of variable dimensions
        domain_var = dataset.createVariable("domain", "c", ("time",))
        domain_var.setncattr("dimensions", "time")
        domain_var.long_name = "Domain variable"
        results = self.cf.check_domain_variables(dataset)
        assert "Domain variable domain should not have non-scalar/non-empty variable dimensions" in results[0].msgs
        # check ragged array results
        dataset = Dataset(STATIC_FILES["indexed_ragged_domain"])
        results = self.cf.check_domain_variables(dataset)
        assert results[0].value[0] == results[0].value[1]


class TestCF1_11(BaseTestCase):
    def setup_method(self):
        self.cf = CF1_11Check()

    @pytest.fixture
    def temperature_dataset(self):
        ds = MockTimeSeries()
        temperature = ds.createVariable("temperature", "f8", ("time",))
        temperature.standard_name = "sea_water_temperature"
        temperature.units = "degC"
        return ds

    # TEST CONFORMANCE 3.1 RECOMMENDED
    def test_temperature_units_metadata(self, temperature_dataset):
        results = self.cf.check_temperature_units_metadata(temperature_dataset)
        expected_msg = (
            "Variable temperature has a temperature related standard_name "
            "and it is recommended that the units_metadata attribute is present and has one of the values "
            "['temperature: difference', 'temperature: on_scale', 'temperature: unknown']"
        )
        _, _, messages = get_results(results)
        assert expected_msg in messages
        # add units_metadata, should be valid now
        temperature_dataset.variables["temperature"].units_metadata = "temperature: on_scale"
        results = self.cf.check_temperature_units_metadata(temperature_dataset)
        scored, out_of, _ = get_results(results)
        assert scored == out_of
        temperature_dataset.variables["temperature"].standard_name = "integral_wrt_depth_of_product_of_potential_temperature_and_sea_water_density"
        temperature_dataset.variables["temperature"].units = "lb degree_F ft-2"
        scored, out_of, _ = get_results(results)
        assert scored == out_of

        # check against compound temperature units
        temperature_dataset.variables["temperature"].standard_name = "square_of_air_temperature"
        temperature_dataset.variables["temperature"].units = "degrees_Celsius2"
        scored, out_of, _ = get_results(results)
        assert scored == out_of

        # check against aliased temperature names
        temperature_dataset.variables["temperature"].standard_name = "equivalent_temperature"
        temperature_dataset.variables["temperature"].units = "degrees_Celsius"
        scored, out_of, _ = get_results(results)
        assert scored == out_of

    # IMPLEMENTATION CONFORMANCE
    def test_time_units_metadata(self):
        """Time units metadata check"""
        dataset = MockTimeSeries()
        results = self.cf.check_time_units_metadata(dataset)
        expected_msg = (
            "Variable time has a calendar attribute of standard and it is "
            "recommended that the units_metadata attribute is present and "
            "has one of the values "
            "['leap_seconds: none', 'leap_seconds: utc', 'leap_seconds: unknown']"
        )
        _, _, messages = get_results(results)
        assert expected_msg in messages
        # add units_metadata, should be valid now
        dataset.variables["time"].units_metadata = "leap_seconds: utc"
        results = self.cf.check_time_units_metadata(dataset)
        # FIXME: test picks up cached version of results from previous run above via
        # get_test_ctx figure out decent way to get clean slate for test
        # results while preserving results for a broader section -- 4.4 here
        scored, out_of, _ = get_results(results)
        assert scored == 1 and out_of == 2

    @pytest.fixture
    def bounds_ds(self):
        ds = MockTimeSeries()
        ds.createDimension("bounds", 2)
        ds.createVariable("time_bounds", "f8", ("time", "bounds"))
        ds.variables["time"].bounds = "time_bounds"
        return ds

    def test_bounds_inherit_attributes(self, bounds_ds):
        # TEST CONFORMANCE 7.3 REQUIRED 4, 5
        results = self.cf.check_bounds_inherit_attributes(bounds_ds)
        scored, out_of, _ = get_results(results)
        assert scored == out_of
        time_bounds = bounds_ds.variables["time_bounds"]
        # expected failure, not in parent variable
        time_bounds.cf_role = "timeseries_id"
        # expected failure, differing value of BI attribute (no seconds)
        time_bounds.calendar = "gregorian"
        # repeated BI attributes variable aren't recommended
        time_bounds.axis = "T"
        results = self.cf.check_bounds_inherit_attributes(bounds_ds)
        scored, out_of, messages = get_results(results)
        assert scored < out_of
        expected_msgs = {
            "Bounds variable time_bounds has the following attributes which must appear on the parent variable time: ['cf_role']",
            "Bounds variable time_bounds and parent variable time have the following non matching boundary related attributes: ['calendar']",
            "Bounds variable time_bounds and parent variable time have the following matching attributes ['axis'].  It is recommended that only the parent variable of the bounds variable contains these attributes",
        }
        assert expected_msgs == set(messages)

    def test_check_add_offset_scale_factor_type(self):
        # TEST CONFORMANCE 8.1 REQUIRED 1/3
        # The scale_factor and add_offset attributes must be either type float or type double, and if both are present they must be the same type.
        dataset = MockTimeSeries()  # time lat lon depth
        temp = dataset.createVariable("temp", "i2", dimensions=("time",))
        temp.setncattr("add_offset", 1.0)
        temp.setncattr("scale_factor", 2.0)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, _ = get_results(r)
        assert score == out_of

        temp.setncattr("add_offset", np.float32(1.0))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert "When both scale_factor and add_offset are supplied for variable temp, they must have the same type" in messages
        # test improper types
        temp.setncattr("add_offset", 1)
        temp.setncattr("scale_factor", 2)
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert "Attribute add_offset must be a float or double" in messages
        assert "Attribute scale_factor must be a float or double" in messages

        del dataset.variables["temp"]
        # TEST CONFORMANCE 8.1 REQUIRED 2/3
        # If the scale_factor and add_offset are type float, the data variable must be one of these types: byte, unsigned byte, short, unsigned short.
        # good float case was already tested
        bad_float = dataset.createVariable("bad_float", "f8", dimensions=("time",))
        bad_float.setncattr("add_offset", np.float32(1.0))
        bad_float.setncattr("scale_factor", np.float32(2.0))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert "When attribute add_offset is of type float variable bad_float must be of type byte, unsigned byte, short, or unsigned short" in messages

        del dataset.variables["bad_float"]
        # TEST CONFORMANCE 8.1 REQUIRED 3/3
        # If the scale_factor and add_offset are type double, the data variable must be one of these types: byte, unsigned byte, short, unsigned short, int, unsigned int
        double_test = dataset.createVariable("double_test", "u4", dimensions=("time",))
        temp.setncattr("add_offset", np.float64(1.0))
        temp.setncattr("scale_factor", np.float64(2.0))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert score == out_of

        del dataset.variables["double_test"]
        double_test = dataset.createVariable("bad_double", "f8", dimensions=("time",))
        double_test.setncattr("add_offset", np.float64(1.0))
        double_test.setncattr("scale_factor", np.float64(2.0))
        r = self.cf.check_add_offset_scale_factor_type(dataset)
        score, out_of, messages = get_results(r)
        assert score < out_of
        assert "When attribute add_offset is of type double variable bad_double must be of type byte, unsigned byte, short, unsigned short, int, or unsigned int" in messages


class TestCF1_12(BaseTestCase):
    def setup_method(self):
        self.cf = CF1_12Check()

    def test_check_conventions_are_cf_1_12(self):
        # TEST CONFORMANCE 2.6.1
        # :Conventions = "CF-1.12", as in CMIP7 files (issue #1348)
        dataset = self.load_dataset(STATIC_FILES["conv_cf_1_12"])
        result = self.cf.check_conventions_version(dataset)
        assert result.value

        # the CF 1.11 suite does not accept CF-1.12
        result = CF1_11Check().check_conventions_version(dataset)
        assert not result.value
        assert result.msgs[0] == '§2.6.1 Conventions global attribute does not contain "CF-1.11"'

        with MockTimeSeries() as dataset:
            dataset.setncattr("Conventions", "CF-1.11")
            result = self.cf.check_conventions_version(dataset)
            assert not result.value
            assert result.msgs[0] == '§2.6.1 Conventions global attribute does not contain "CF-1.12"'

    # TEST CONFORMANCE 2.5 REQUIRED 1/1 (CF §1.3 Terminology)
    @pytest.mark.parametrize("group_path", ["/", "/ocean", "/ocean/instruments"])
    def test_rejects_1d_vlen_string_with_same_dimension_name(self, group_path):
        with MockNetCDF() as ds:
            ds.createDimension("station", 2)
            group = ds if group_path == "/" else ds.createGroup(group_path)
            group.createVariable("station", str, ("station",))

            results = self.cf.check_string_variables_not_same_dimension_name(ds)

            score, out_of, messages = get_results(results)
            assert (score, out_of) == (0, 1)
            assert len(messages) == 1
            assert "station" in messages[0]
            assert results[0].weight == self.cf.HIGH
            assert results[0].name == "§1.3 Terminology"

    def test_fixed_length_character_labels(self):
        with MockNetCDF() as ds:
            ds.createDimension("station", 2)
            ds.createDimension("strlen", 8)
            ds.createVariable("station", "S1", ("station", "strlen"))

            results = self.cf.check_string_variables_not_same_dimension_name(ds)

            score, out_of, messages = get_results(results)
            assert score == out_of
            assert messages == []

    def test_numeric_coordinate_variables(self):
        with MockTimeSeries() as ds:
            results = self.cf.check_string_variables_not_same_dimension_name(ds)

            score, out_of, messages = get_results(results)
            assert score == out_of
            assert messages == []

    @pytest.mark.parametrize(
        ("name", "dimensions"),
        [
            ("station_name", ("station",)),
            ("station", ()),
            ("station", ("station", "observation")),
        ],
    )
    def test_allowed_vlen_string_variables(self, name, dimensions):
        with MockNetCDF() as ds:
            ds.createDimension("station", 2)
            ds.createDimension("observation", 3)
            ds.createVariable(name, str, dimensions)

            results = self.cf.check_string_variables_not_same_dimension_name(ds)

            score, out_of, messages = get_results(results)
            assert score == out_of
            assert messages == []

    def test_checks_all_variables_and_groups(self):
        with MockTimeSeries() as ds:
            ds.createDimension("station", 2)
            ds.createDimension("strlen", 8)
            ds.createVariable("station", "S1", ("station", "strlen"))
            ds.createVariable("station_name", str, ("station",))
            for path in ("/ocean", "/atmosphere/instruments"):
                ds.createGroup(path).createVariable("station", str, ("station",))

            results = self.cf.check_string_variables_not_same_dimension_name(ds)

            score, out_of, messages = get_results(results)
            assert out_of - score == 2
            assert len(messages) == 2


class TestCFUtil(BaseTestCase):
    """
    Class to test the cfutil module.
    """

    def test_is_variable_valid_ragged_array_repr_featureType(self):
        nc = MockRaggedArrayRepr("timeseries", "indexed")

        # add a variable that isn't recognized as geophysical
        v = nc.createVariable("data1", "d", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "blah")
        assert not (cfutil.is_variable_valid_ragged_array_repr_featureType(nc, "data1"))

        # add geophysical variable with correct dimension
        nc = MockRaggedArrayRepr("timeseries", "indexed")
        v = nc.createVariable("data1", "d", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("standard_name", "sea_water_pressure")
        # test the variable
        assert cfutil.is_variable_valid_ragged_array_repr_featureType(nc, "data1")

        # add good variable and another variable, this time with the improper dimension
        nc = MockRaggedArrayRepr("timeseries", "indexed")
        v = nc.createVariable("data1", "d", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("standard_name", "sea_water_pressure")
        v2 = nc.createVariable("data2", "d", ("INSTANCE_DIMENSION",), fill_value=None)
        v2.setncattr("standard_name", "sea_water_salinity")

        # good variable should pass, second should fail
        assert cfutil.is_variable_valid_ragged_array_repr_featureType(nc, "data1")
        assert not (cfutil.is_variable_valid_ragged_array_repr_featureType(nc, "data2"))

    def test_is_dataset_valid_ragged_array_repr_featureType(self):
        # first test single featureType

        # ----- timeseries, indexed ----- #

        nc = MockRaggedArrayRepr("timeseries", "indexed")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries")

        # we'll add another cf_role variable
        nc = MockRaggedArrayRepr("timeseries", "indexed")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries"))

        # we'll add another index variable, also bad
        nc = MockRaggedArrayRepr("timeseries", "indexed")
        v = nc.createVariable("index_var2", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("instance_dimension", "INSTANCE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries"))

        # ----- timeseries, contiguous ----- #
        nc = MockRaggedArrayRepr("timeseries", "contiguous")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries")

        # add another cf_role var, bad
        nc = MockRaggedArrayRepr("timeseries", "contiguous")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries"))

        # add another count variable, bad
        v = nc.createVariable(
            "count_var2",
            "i",
            ("INSTANCE_DIMENSION",),
            fill_value=None,
        )
        v.setncattr("sample_dimension", "SAMPLE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "timeseries"))

        # ----- profile, indexed ----- #

        nc = MockRaggedArrayRepr("profile", "indexed")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile")

        # add another cf_role var
        nc = MockRaggedArrayRepr("profile", "indexed")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile"))

        # we'll add another index variable, also bad
        nc = MockRaggedArrayRepr("profile", "indexed")
        v = nc.createVariable("index_var2", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("instance_dimension", "INSTANCE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile"))

        # ----- profile, contiguous ----- #
        nc = MockRaggedArrayRepr("profile", "contiguous")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile")

        # add another cf_role var
        nc = MockRaggedArrayRepr("profile", "contiguous")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile"))

        # we'll add another count variable, also bad
        nc = MockRaggedArrayRepr("profile", "contiguous")
        v = nc.createVariable(
            "index_var2",
            "i",
            ("INSTANCE_DIMENSION",),
            fill_value=None,
        )
        v.setncattr("sample_dimension", "SAMPLE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "profile"))

        # ----- trajectory, indexed ----- #
        nc = MockRaggedArrayRepr("trajectory", "indexed")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory")

        # add another cf_role var
        nc = MockRaggedArrayRepr("trajectory", "indexed")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory"))

        # we'll add another index variable, also bad
        nc = MockRaggedArrayRepr("trajectory", "indexed")
        v = nc.createVariable("index_var2", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v.setncattr("instance_dimension", "INSTANCE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory"))

        # ----- trajectory, contiguous ----- #
        nc = MockRaggedArrayRepr("trajectory", "contiguous")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory")

        # add another cf_role var
        nc = MockRaggedArrayRepr("trajectory", "contiguous")
        v = nc.createVariable("var2", "i", ("INSTANCE_DIMENSION",), fill_value=None)
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory"))

        # we'll add another count variable, also bad
        nc = MockRaggedArrayRepr("trajectory", "contiguous")
        v = nc.createVariable(
            "index_var2",
            "i",
            ("INSTANCE_DIMENSION",),
            fill_value=None,
        )
        v.setncattr("sample_dimension", "SAMPLE_DIMENSION")
        assert not (cfutil.is_dataset_valid_ragged_array_repr_featureType(nc, "trajectory"))

        # ----- now test compound featureType ----- #

        # ----- timeSeriesProfile ----- #
        nc = MockRaggedArrayRepr("timeSeriesProfile")

        # NOTE
        # has no geophysical vars, so should (?) (will) fail
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "timeseriesprofile",
            )
        )

        # add a geophysical variable and test again
        nc = MockRaggedArrayRepr("timeSeriesProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v1.setncattr("standard_name", "pressure")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(
            nc,
            "timeseriesprofile",
        )

        nc = MockRaggedArrayRepr("timeSeriesProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        # add a third cf_role variable - this should fail
        v = nc.createVariable(
            "cf_role_var3",
            "i",
            ("INSTANCE_DIMENSION",),
            fill_value=None,
        )
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "timeseriesprofile",
            )
        )

        # set the index variable to have an incorrect attr
        nc = MockRaggedArrayRepr("timeSeriesProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        nc.variables["station_index_variable"].instance_dimension = "SIKE!"

        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "timeseriesprofile",
            )
        )

        # change the sample_dimension attr on the count variable, bad
        nc = MockRaggedArrayRepr("timeSeriesProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        nc.variables["counter_var"].sample_dimension = "SIKE!"

        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "timeseriesprofile",
            )
        )

        # give another geophysical data variable a different dimension
        nc = MockRaggedArrayRepr("timeSeriesProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v1 = nc.createVariable(
            "data2",
            "i",
            ("STATION_DIMENSION",),
            fill_value=None,  # bad!
        )
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "timeseriesprofile",
            )
        )

        # ----- trajectoryProfile ----- #
        nc = MockRaggedArrayRepr("trajectoryProfile")

        # NOTE
        # has no geophysical vars, so should (?) (will) fail
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "trajectoryprofile",
            )
        )

        # add a geophysical variable and test again
        nc = MockRaggedArrayRepr("trajectoryProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v1.setncattr("standard_name", "pressure")
        assert cfutil.is_dataset_valid_ragged_array_repr_featureType(
            nc,
            "trajectoryprofile",
        )

        nc = MockRaggedArrayRepr("trajectoryProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        # add a third cf_role variable - this should fail
        v = nc.createVariable(
            "cf_role_var3",
            "i",
            ("INSTANCE_DIMENSION",),
            fill_value=None,
        )
        v.setncattr("cf_role", "yeetyeet_id")
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "trajectoryprofile",
            )
        )

        # set the index variable to have an incorrect attr
        nc = MockRaggedArrayRepr("trajectoryProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        nc.variables["station_index_variable"].instance_dimension = "SIKE!"

        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "trajectoryprofile",
            )
        )

        # change the sample_dimension attr on the count variable, bad
        nc = MockRaggedArrayRepr("trajectoryProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        nc.variables["counter_var"].sample_dimension = "SIKE!"

        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "trajectoryprofile",
            )
        )

        # give another geophysical data variable a different dimension
        nc = MockRaggedArrayRepr("trajectoryProfile")
        v1 = nc.createVariable("data1", "i", ("SAMPLE_DIMENSION",), fill_value=None)
        v1 = nc.createVariable(
            "data2",
            "i",
            ("STATION_DIMENSION",),
            fill_value=None,  # bad!
        )
        assert not (
            cfutil.is_dataset_valid_ragged_array_repr_featureType(
                nc,
                "trajectoryprofile",
            )
        )


class TestQuantization:
    @pytest.mark.parametrize("algorithm", ["bitround", "bitgroom", "digitround", "granular_bitround"])
    @pytest.mark.parametrize("dtype", ["f4", "f8"])
    def test_valid_metadata(self, algorithm, dtype):
        with MockNetCDF() as ds:
            container = ds.createVariable("quantization_info", "S1")
            container.algorithm = algorithm
            container.implementation = "libnetcdf version 4.9.2 (test build)"
            variable = ds.createVariable("temperature", dtype)
            variable.quantization = "quantization_info"
            attribute = "quantization_nsb" if algorithm == "bitround" else "quantization_nsd"
            variable.setncattr(attribute, 3)
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert score == total and total > 0
            assert not messages

    @pytest.mark.parametrize(
        ("target", "attribute", "value", "expected"),
        [
            ("data", "quantization", 1, "quantization must be a string"),
            ("data", "quantization", "missing", "does not exist"),
            ("data", "quantization", "missing/info", "does not exist"),
            ("data", "quantization", "info/", "does not exist"),
            ("data", "quantization", "missing/../info", "does not exist"),
            ("container", "algorithm", "unknown", "must have an algorithm"),
            ("container", "algorithm", [1, 2], "must have an algorithm"),
            ("container", "implementation", "unknown", "implementation must have the form"),
            ("data", "quantization_nsb", 0, "between 1 and 23"),
            ("data", "quantization_nsb", 24, "between 1 and 23"),
            ("data", "quantization_nsb", 3.5, "integer quantization_nsb"),
            ("data", "quantization_nsb", [2, 3], "integer quantization_nsb"),
        ],
    )
    def test_invalid_metadata(self, target, attribute, value, expected):
        with MockNetCDF() as ds:
            container = ds.createVariable("info", "S1")
            container.algorithm = "bitround"
            container.implementation = "libnetcdf version 4.9.2"
            variable = ds.createVariable("temperature", "f4")
            variable.quantization = "info"
            variable.quantization_nsb = 3
            (variable if target == "data" else container).setncattr(attribute, value)
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert score < total
            assert any(expected in message for message in messages)

    @pytest.mark.parametrize("attribute", ["coordinates", "formula_terms", "cell_measures", "ancillary_variables"])
    def test_referenced_variables(self, attribute):
        with MockNetCDF() as ds:
            container = ds.createVariable("info", "S1")
            container.algorithm = "bitround"
            container.implementation = "libnetcdf version 4.9.2"
            variable = ds.createVariable("metric", "f4")
            variable.quantization = "info"
            variable.quantization_nsb = 3
            data = ds.createVariable("data", "f4")
            data.setncattr(attribute, "metric" if attribute in {"coordinates", "ancillary_variables"} else "area: metric")
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert (score == total) == (attribute == "ancillary_variables")

    @pytest.mark.parametrize(
        ("reference", "path"),
        [
            ("info", "/info"),
            ("/info", "/info"),
            ("../info", "/info"),
            ("../metadata/info", "/metadata/info"),
            ("/metadata/info", "/metadata/info"),
            ("container name", "/container name"),
        ],
    )
    def test_container_reference(self, reference, path):
        with MockNetCDF() as ds:
            container = ds.createVariable(path, "S1")
            container.algorithm = "bitround"
            container.implementation = "libnetcdf version 4.9.2"
            variable = ds.createGroup("ocean").createVariable("temperature", "f4")
            variable.quantization = reference
            variable.quantization_nsb = 3
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert score == total and total > 0

    def test_unquantized_and_older_versions(self):
        with MockNetCDF() as ds:
            ds.createVariable("temperature", "f4")
            assert CF1_12Check().check_quantization(ds) == []
            assert not hasattr(CF1_11Check(), "check_quantization")

    @pytest.mark.parametrize("dtype,algorithm,limit", [("f4", "bitround", 23), ("f8", "bitround", 52), ("f4", "bitgroom", 7), ("f8", "bitgroom", 15)])
    @pytest.mark.parametrize("offset", [-1, 0, 1])
    def test_precision_limits(self, dtype, algorithm, limit, offset):
        with MockNetCDF() as ds:
            container = ds.createVariable("info", "S1")
            container.algorithm = algorithm
            container.implementation = "NCO version 5.2.7"
            variable = ds.createVariable("temperature", dtype)
            variable.quantization = "info"
            variable.setncattr("quantization_nsb" if algorithm == "bitround" else "quantization_nsd", limit + offset)
            score, total, _ = get_results(CF1_12Check().check_quantization(ds))
            assert (score == total) == (offset <= 0)

    @pytest.mark.parametrize("dtype", ["i4", "S1", str])
    def test_nonfloating_variables(self, dtype):
        with MockNetCDF() as ds:
            container = ds.createVariable("info", "S1")
            container.algorithm = "bitround"
            container.implementation = "NCO version 5.2.7"
            variable = ds.createVariable("data", dtype)
            variable.quantization = "info"
            variable.quantization_nsb = 3
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert score < total
            assert any("floating-point" in message for message in messages)

    def test_coordinate_variable(self):
        with MockNetCDF() as ds:
            ds.createDimension("time", 2)
            container = ds.createVariable("info", "S1")
            container.algorithm = "bitround"
            container.implementation = "NCO version 5.2.7"
            variable = ds.createVariable("time", "f8", ("time",))
            variable.quantization = "info"
            variable.quantization_nsb = 3
            score, total, messages = get_results(CF1_12Check().check_quantization(ds))
            assert score < total
            assert any("domain metrics" in message for message in messages)
