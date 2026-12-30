"""One explicit candidate parameter set across HeLa assay preparations.

No assay label enters this function. The caller supplies only the well,
finite/buffered boundary conditions, and measured starting fractions.
The oxygen intervention is an external condition. When specified use
the same full 1% expression program in every hypoxia readout.
"""

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import replace

from .cell import CellConfig
from . import adaptation, crowding, fuel, lower, survival
from .glucose_transport import SUPPORT
from .preparations import PREPARATIONS

# Net h^-1 from an exponential fit to the mean 0–72 h untreated HeLa
# image counts in Fig 6b, doi:10.1038/s42003-026-10272-2. See
# calibration/hela/outputs/density/development.csv. Treating these
# segmented objects as live cells across studies is a strong assumption.
NET_H = 0.022751205


_projection = ContextVar("shared_hela_projection", default=None)


@contextmanager
def projection(bundle):
    """Use one optional extension across unchanged assay preparation calls."""
    token = _projection.set(bundle)
    try:
        yield
    finally:
        _projection.reset(token)


def configure(boundary):
    """Reset kinetic options together. Retain physical experimental inputs."""
    cfg = CellConfig(
        well=boundary.well,
        start_fractions=boundary.start_fractions,
        finite_glucose=boundary.finite_glucose,
        finite_organic_acids=boundary.finite_organic_acids,
    )
    # Common q/Q delivery from the two-preparation comparison, including
    # tRNA turnover, without the HeLa S3 activity switches. Preserve the
    # number of actual cells and medium volume for each assay.
    cfg = PREPARATIONS["common"].configure(cfg, cells=cfg.well.initial_cells)
    cfg = lower.storage_response(fuel.responsive(cfg), effectors=True)
    loss = survival.calibrated()
    return replace(
        cfg,
        unified=_projection.get(),
        translation=replace(cfg.translation, template_prior="focused", mitochondrial_turnover=True),
        growth_limit=crowding.Limit.from_net(NET_H, cfg.well.c.growth, loss),
        glucose_support=SUPPORT["partial"],
        adaptation=adaptation.Parameters(),
        survival=loss,
    )
