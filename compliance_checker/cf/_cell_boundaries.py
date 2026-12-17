"""Bounded-memory implementation details for CF cell-boundary checks.

Adapted from the runtime fixes authored by sol1105 (Martin) in
ESGF/cc-plugin-wcrp, commits c2eb811 and 41d4877 (PR #105).
"""

import numpy as np

_CELL_BOUNDARY_CHUNK_VALUES = 262_144
_MAX_CHUNK_CACHE_BYTES = 64 * 1024 * 1024


def _cell_boundary_slices(shape, vertices):
    """Yield slices that limit the number of boundary values read at once."""
    if not shape:
        yield ()
        return

    cells_per_chunk = max(1, _CELL_BOUNDARY_CHUNK_VALUES // vertices)
    inner_cells = 1
    chunk_axis = len(shape) - 1
    for axis in range(len(shape) - 1, -1, -1):
        if inner_cells > cells_per_chunk:
            break
        chunk_axis = axis
        inner_cells *= shape[axis]

    trailing_cells = max(1, int(np.prod(shape[chunk_axis + 1 :])))
    chunk_length = max(1, cells_per_chunk // trailing_cells)
    for prefix in np.ndindex(shape[:chunk_axis]):
        for start in range(0, shape[chunk_axis], chunk_length):
            yield (
                *(slice(index, index + 1) for index in prefix),
                slice(start, min(start + chunk_length, shape[chunk_axis])),
                *(slice(None) for _ in shape[chunk_axis + 1 :]),
            )


def _count_points_outside_cells(centers, bnds, is_lon):
    """Count points that lie outside the bounding box of their cell."""
    # Bounding-box test: center must lie within [min(bnds), max(bnds)] along
    # the last (vertex) axis. Works for intervals (N, 2) as well as for
    # polygonal / unstructured cell bounds (N, nvertices).
    bmin = bnds.min(axis=-1)
    bmax = bnds.max(axis=-1)

    # Longitude-wrap awareness: for longitude coordinates, cells crossing the
    # antimeridian have vertices on both sides of +/-180 and the raw bounding
    # box spans almost the whole globe. Unwrap vertices relative to the cell
    # center so the min/max reflects the true (wrapped) cell.
    if is_lon:
        wrap = np.asarray(np.ma.filled(bmax - bmin > 180.0, False), dtype=bool)
        if wrap.any():
            bnds_mask = np.ma.getmaskarray(bnds)
            c_mask = np.ma.getmaskarray(centers)[..., None]
            bnds_data = np.asarray(np.ma.getdata(bnds), dtype=float)
            c_col = np.asarray(np.ma.getdata(centers), dtype=float)[..., None]
            with np.errstate(invalid="ignore"):
                delta = bnds_data - c_col
                delta = np.where(delta > 180.0, delta - 360.0, delta)
                delta = np.where(delta < -180.0, delta + 360.0, delta)
            unwrap = wrap[..., None] & (~bnds_mask) & (~c_mask)
            bnds_unwrapped = np.where(unwrap, c_col + delta, bnds_data)
            bnds = np.ma.array(bnds_unwrapped, mask=bnds_mask) if np.ma.isMaskedArray(bnds) else bnds_unwrapped
            bmin = bnds.min(axis=-1)
            bmax = bnds.max(axis=-1)

    # A float tolerance accommodates common float32/float64 precision
    # mismatches between coordinate and bounds variables.
    tol = 0.0
    if centers.dtype.kind == "f" or bnds.dtype.kind == "f":
        rtol = 1e-5
        atol = 1e-8
        tol = atol + rtol * np.maximum(np.abs(bmin), np.abs(bmax))
    bad = (centers < bmin - tol) | (centers > bmax + tol)
    if np.ma.is_masked(bad):
        bad = bad.filled(False)
    return int(np.asarray(bad, dtype=bool).sum())


def _enlarge_chunk_cache(boundary_variable):
    """Make sure one complete HDF5 chunk of the bounds fits in the cache.

    Otherwise a large compressed chunk is decompressed again for every block
    that is read from it. Returns the previous cache settings, or ``None`` if
    nothing was changed.
    """
    chunks = boundary_variable.chunking()
    if not isinstance(chunks, (list, tuple)):
        return None
    original_cache = boundary_variable.get_var_chunk_cache()
    trailing_chunks = int(np.ceil(boundary_variable.shape[-1] / chunks[-1]))
    cache_size = min(
        int(np.prod(chunks)) * boundary_variable.dtype.itemsize * trailing_chunks,
        _MAX_CHUNK_CACHE_BYTES,
    )
    if original_cache[0] >= cache_size:
        return None
    boundary_variable.set_var_chunk_cache(cache_size, original_cache[1], original_cache[2])
    return original_cache
