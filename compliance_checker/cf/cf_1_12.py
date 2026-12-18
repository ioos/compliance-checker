import re

import numpy as np

from compliance_checker.base import BaseCheck
from compliance_checker.cf.cf_1_11 import CF1_11Check
from compliance_checker.util import iter_variables


class CF1_12Check(CF1_11Check):
    _cc_spec_version = "1.12"
    _cc_url = "https://cfconventions.org/Data/cf-conventions/cf-conventions-1.12/cf-conventions.html"

    def __init__(self, options=None):
        super().__init__(options)
        self.section_titles["1.3"] = "§1.3 Terminology"
        self.section_titles["8.4"] = "§8.4 Lossy Compression via Quantization"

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

    def check_quantization(self, ds):
        """Validate CF 1.12 quantization metadata without reading data arrays."""

        def resolve_variable(group, name):
            if "/" not in name:
                while group is not None and name not in group.variables:
                    group = group.parent
                return group.variables.get(name) if group is not None else None

            if name.startswith("/"):
                group = ds
            *groups, variable_name = name.split("/")
            for part in groups:
                if part in ("", "."):
                    continue
                group = group.parent if part == ".." else group.groups.get(part)
                if group is None:
                    return None
            return group.variables.get(variable_name)

        quantized = [var for var in iter_variables(ds) if "quantization" in var.ncattrs()]
        if not quantized:
            return []

        restricted = set()
        for variable in iter_variables(ds):
            if variable.dimensions == (variable.name,):
                restricted.add(variable)
            for attribute in ("coordinates", "formula_terms", "cell_measures"):
                value = getattr(variable, attribute, None)
                if not isinstance(value, str):
                    continue
                names = value.split() if attribute == "coordinates" else re.findall(r"[^\s:]+\s*:\s*([^\s:]+)", value)
                for name in names:
                    target = resolve_variable(variable.group(), name)
                    if target is not None and target is not variable:
                        restricted.add(target)

        results = []
        algorithms = {"bitround", "bitgroom", "digitround", "granular_bitround"}
        for variable in quantized:
            ctx = self.get_test_ctx(BaseCheck.HIGH, self.section_titles["8.4"], variable)
            dtype = np.dtype(variable.dtype)
            ctx.assert_true(dtype.kind == "f", f"Quantized variable {variable.name} must have a floating-point data type")
            ctx.assert_true(variable not in restricted, f"Variable {variable.name} must not be quantized because it supplies coordinates or domain metrics")
            reference = variable.getncattr("quantization")
            valid_reference = isinstance(reference, str) and bool(reference.strip())
            ctx.assert_true(valid_reference, f"Variable {variable.name}: quantization must be a string naming a quantization container variable")
            if not valid_reference:
                results.append(ctx.to_result())
                continue
            container = resolve_variable(variable.group(), reference)
            ctx.assert_true(container is not None, f"Variable {variable.name}: quantization container {reference} does not exist")
            if container is None:
                results.append(ctx.to_result())
                continue
            algorithm = getattr(container, "algorithm", None)
            valid_algorithm = isinstance(algorithm, str) and algorithm in algorithms
            ctx.assert_true(valid_algorithm, f"Quantization container {reference} must have an algorithm of bitround, bitgroom, digitround, or granular_bitround")
            implementation = getattr(container, "implementation", None)
            valid_implementation = isinstance(implementation, str) and re.fullmatch(r"[^\s()]+\s+version\s+[^\s()]+(?:\s+\([^()]*\))?", implementation) is not None
            ctx.assert_true(valid_implementation, f"Quantization container {reference}: implementation must have the form 'software-name version version-string [( optional-information )]'")
            if valid_algorithm:
                attribute = "quantization_nsb" if algorithm == "bitround" else "quantization_nsd"
                precision = np.asarray(getattr(variable, attribute, None))
                valid_precision = precision.ndim == 0 and precision.dtype.kind in "iu"
                ctx.assert_true(valid_precision, f"Variable {variable.name} must have an integer {attribute} attribute")
                if valid_precision and dtype.kind == "f":
                    limit = (23 if dtype.itemsize == 4 else 52) if algorithm == "bitround" else (7 if dtype.itemsize == 4 else 15)
                    ctx.assert_true(1 <= precision.item() <= limit, f"Variable {variable.name}: {attribute} must be between 1 and {limit}")
            results.append(ctx.to_result())
        return results
