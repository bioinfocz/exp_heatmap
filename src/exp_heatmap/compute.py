"""Python entry point for the same computation as the vNext compute command."""

from .vnext_compute import compute_raw


def compute(zarr_dir, panel_file, output_dir, test="xpehh", chunked=False, **settings):
    """Write raw pair statistics, population counts, sidecars and the run inventory.

    The historical positional arguments and `test` keyword are accepted. Pass
    `assembly` if the prepared input has no genome build. Scientific settings
    follow `compute_raw`, including `legacy=True` for v1.3.2 numerics.
    """
    return compute_raw(zarr_dir, panel_file, output_dir, test, chunked=chunked, **settings)
