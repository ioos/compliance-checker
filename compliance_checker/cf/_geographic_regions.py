"""CF geographic-region label decoding.

Adapted from the runtime fixes authored by sol1105 (Martin) in
ESGF/cc-plugin-wcrp, commits c2eb811 and 41d4877 (PR #105).
The standardized names below are CF region-list version 5 (2024-11-12).
"""

import numpy as np
from netCDF4 import chartostring

_CF_REGION_NAMES = frozenset(
    [
        "africa",
        "antarctica",
        "arabian_sea",
        "aral_sea",
        "arctic_ocean",
        "asia",
        "atlantic_arctic_ocean",
        "atlantic_ocean",
        "australia",
        "baltic_sea",
        "barents_opening",
        "barents_sea",
        "beaufort_sea",
        "bellingshausen_sea",
        "bering_sea",
        "bering_strait",
        "black_sea",
        "canadian_archipelago",
        "caribbean_sea",
        "caspian_sea",
        "central_america",
        "chukchi_sea",
        "contiguous_united_states",
        "davis_strait",
        "denmark_strait",
        "drake_passage",
        "east_china_sea",
        "english_channel",
        "eurasia",
        "europe",
        "faroe_scotland_channel",
        "florida_bahamas_strait",
        "fram_strait",
        "gibraltar_strait",
        "global",
        "global_land",
        "global_ocean",
        "great_lakes",
        "greenland",
        "gulf_of_alaska",
        "gulf_of_mexico",
        "hudson_bay",
        "iceland_faroe_channel",
        "indian_ocean",
        "indian_pacific_ocean",
        "indo_pacific_ocean",
        "indonesian_throughflow",
        "irish_sea",
        "lake_baykal",
        "lake_chad",
        "lake_malawi",
        "lake_tanganyika",
        "lake_victoria",
        "mediterranean_sea",
        "mozambique_channel",
        "north_america",
        "north_sea",
        "northern_hemisphere",
        "norwegian_sea",
        "pacific_equatorial_undercurrent",
        "pacific_ocean",
        "persian_gulf",
        "red_sea",
        "ross_sea",
        "sea_of_japan",
        "sea_of_okhotsk",
        "south_america",
        "south_china_sea",
        "southern_hemisphere",
        "southern_ocean",
        "taiwan_luzon_straits",
        "weddell_sea",
        "windward_passage",
        "yellow_sea",
    ]
)


def _is_region_flag_variable(variable):
    """Return True for a numeric ``standard_name = region`` variable.

    The CF standard name table allows such variables to hold flags that are
    translated to region names by ``flag_values`` and ``flag_meanings``.
    """
    return np.dtype(variable.dtype).kind in "biuf"


def _words(value):
    """Split an attribute holding blank separated words (str, bytes or array)."""
    if value is None:
        return []
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    if isinstance(value, str):
        return value.split()
    return [word for item in np.atleast_1d(value).ravel() for word in _words(item)]


def _region_labels(variable):
    """Return the region names stored in a ``standard_name = region`` variable.

    Handles a single name or several names, stored either as a char array
    (last dimension is the string length) or as a string variable. Trailing
    spaces and NUL characters used to fill fixed-width labels are removed, and
    masked or empty labels are skipped. For numeric flag variables, the names
    are taken from ``flag_meanings`` without reading the data.
    """
    if _is_region_flag_variable(variable):
        return _words(getattr(variable, "flag_meanings", None))
    regions = variable[:]
    data = np.ma.getdata(regions)
    if data.dtype.kind not in "SUO":
        # Nothing readable as text, e.g. an unwritten scalar char variable.
        return []
    mask = np.ma.getmaskarray(regions)
    if mask.any():
        data = np.where(mask, b"" if data.dtype.kind == "S" else "", data)
    # Join the final character dimension into labels, leaving any preceding
    # dimensions intact so each region is checked separately.
    if data.dtype == np.dtype("S1"):
        data = chartostring(data)
    labels = []
    for region in np.atleast_1d(data).ravel():
        if isinstance(region, bytes):
            region = region.decode("utf-8", errors="replace")
        label = str(region).rstrip("\x00 ")
        if label:
            labels.append(label)
    return labels
