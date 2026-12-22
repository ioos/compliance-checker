import compliance_checker.cf.util as cfutil
from compliance_checker.base import BaseCheck, TestCtx
from compliance_checker.cf import util
from compliance_checker.cf.cf_1_11 import CF1_11Check
from compliance_checker.util import iter_variables


class CF1_12Check(CF1_11Check):
    _cc_spec_version = "1.12"
    _cc_url = "https://cfconventions.org/Data/cf-conventions/cf-conventions-1.12/cf-conventions.html"
    # CF 1.12 §4.4.2 adds the utc and tai calendars
    _standard_calendars = CF1_11Check._standard_calendars | {"utc", "tai"}
    # calendars which may carry the leap_seconds keyword in units_metadata
    _leap_seconds_calendars = frozenset(
        {"standard", "gregorian", "proleptic_gregorian", "julian"},
    )

    def __init__(self, options=None):
        super().__init__(options)
        self.section_titles["1.3"] = "§1.3 Terminology"

    def check_string_variables_not_same_dimension_name(self, ds):
        """
        Checks that string variables don't have the same variable name as a dimension
        to avoid confusion with coordinate variables.
        """
        results = []
        for var in iter_variables(ds):
            if var.dtype is str:
                # IMPLEMENTATION CONFORMANCE 2.5 REQUIRED 1/1
                # However, in the CF specification itself, this requirement
                # resides in section 1.3
                var_str_test = self.get_test_ctx(BaseCheck.HIGH, self.section_titles["1.3"], var)
                var_str_test.out_of += 1
                # TODO: is this redundant with other coordinate variables we've already gathered?
                # Maybe use those instead?
                if var.ndim == 1 and var.dimensions[0] == var.name:
                    var_str_test.messages = [
                        f"One-dimensional variable length string variable {var.name} must not have the same name as its dimension's name to prevent confusion with coordinate variables",
                    ]
                else:
                    var_str_test.score += 1
                results.append(var_str_test.to_result())
        return results

    def check_time_units_metadata_calendar(self, ds):
        """
        CF §4.4.3: a time coordinate variable must not have a units_metadata
        attribute if its calendar attribute is anything other than standard,
        gregorian, proleptic_gregorian or julian.
        """
        results = []
        coord_var_names = {var.name for var in util.find_coord_vars(ds)}
        for name in cfutil.get_time_variables(ds):
            if name not in coord_var_names:
                continue
            time_var = ds.variables[name]
            calendar = getattr(time_var, "calendar", None)
            # no calendar means the default (standard) calendar
            if not hasattr(time_var, "units_metadata") or not isinstance(calendar, str):
                continue
            # IMPLEMENTATION CONFORMANCE 4.4.3 REQUIRED 2/3
            test_ctx = TestCtx(BaseCheck.HIGH, self.section_titles["4.4"], variable=name)
            test_ctx.assert_true(
                calendar.lower() in self._leap_seconds_calendars,
                f"Time coordinate variable {name} has calendar {calendar} and must not "
                "have a units_metadata attribute, which is only allowed with the "
                f"calendars {sorted(self._leap_seconds_calendars)}",
            )
            results.append(test_ctx.to_result())
        return results
