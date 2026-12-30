"""Concentration and delivery hypotheses for the same cell.

Retrospective comparison in calibration/hela/retention_score.py, grid
committed in 54a9ba368. Parameters are grouped scenarios. Preserve the
original pulse and operational references when no preparation is requested.
"""

from dataclasses import dataclass, replace

from .salvage import Salvage


@dataclass(frozen=True)
class Preparation:
    initial_cells: float
    trna_scale: float
    kinetics: Salvage

    def configure(self, cfg, *, cells=None):
        """A caller's explicit well size takes priority over historical defaults."""
        return replace(
            cfg,
            well=replace(cfg.well, initial_cells=self.initial_cells if cells is None else cells),
            kinetics=self.kinetics,
            trna_scale=self.trna_scale,
        )


# Q-kinase effective h^-1 at low Q and permissive ATP. Derived from
# the QNG1 knockout in Hung Fig 4I assuming a particular starting count,
# carrier rate, saturation and zero Q efflux. Reusing the number under
# changed assumptions is a transfer hypothesis. No measured kinase kcat.
HUNG_PHOS = 0.43376344069679834
# Retrospective candidate 439. Same enzyme and tRNA hypotheses in
# two preparations with different effective delivery. The rate constant
# for q/Q return to medium is phenomenological. No exporter identified.
LATE = Salvage(capacity_scale=0.3, q_export_h=0.9, Q_export_h=0.2, phosphorylation_h=HUNG_PHOS)
PREPARATIONS = {
    "reference": Preparation(250000.0, 1.0, Salvage(q_export_h=1.8)),
    "pulse": Preparation(250000.0, 1.0, Salvage()),
    "early": Preparation(250000.0, 1.75, replace(LATE, capacity_scale=1.75)),
    "late": Preparation(1000000.0, 1.75, LATE),
    # Candidate 310, force the same normalized capacity in both cultures.
    "common": Preparation(
        543243.1954976661, 1.75, replace(LATE, capacity_scale=1.0, phosphorylation_h=0.1)
    ),
}


CONVERSION = ("hung", "phosphorylation", "return")


def conversion(cfg, mode):
    """Transfer the 24 h KO calibration as one block or two separate factors.

    Hung et al. doi:10.1093/nar/gkac1231 Fig 4I, 250 nM Q in QNG1-KO
    HeLa. HUNG_PHOS was inferred assuming no Q return, before adding
    population and energy feedback. The earlier 1.8/h free-base return
    came from the S9 study. q return has no effect on unsalvaged Q when
    QNG1 is missing and the cells have no initial q marks.
    """
    if mode not in CONVERSION:
        raise ValueError(mode)
    k = cfg.kinetics
    if mode in ("hung", "phosphorylation"):
        k = replace(k, phosphorylation_h=HUNG_PHOS)
    if mode in ("hung", "return"):
        k = replace(k, q_export_h=1.8, Q_export_h=0.0)
    return replace(cfg, kinetics=k)
