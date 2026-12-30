"""A leucine-sensitive increment to the host's long-lived protein loss.

See calibration/hela/human_gem/genome_data/autophagy. The experiments
quantify net degradation completed in a labeled pool. Model this flux
directly. Do not add the fed loss a second time, count it as UPS substrate
or send proteins into the serum albumin compartment.
"""

from dataclasses import dataclass
from math import log

import numpy as np

from .units import AA, L
from .units import MOLECULES_PER_FMOL as F

# Wolfson et al., doi:10.1126/science.aab2674, recombinant Sestrin2.
# Transfer the binding scale only, not a measured HeLa activation curve.
KD_MM = 0.020
CLIENTS = ("slow", "typical")
PROTEINS = ("SESN2", "ATG7", "ATG3", "ATG12", "ATG5", "ATG16L1")


@dataclass(frozen=True)
class Bulk:
    retired: dict[str, float]  # host normalized protein amounts lost per hour
    residues: np.ndarray  # fmol/cell/h, gross delivered before recovery fraction
    chains: float
    pg_h: float
    atp: float
    sesn2: float
    atg7: float
    assembled: float
    drive: float
    dsignal: float


class Autophagy:
    """Use current substrate, sensor and conjugation machinery abundance."""

    def __init__(self, program, policy):
        from .residues import members, site_members

        self.policy = policy
        self.selected = np.array([program.names.index(k) for k in CLIENTS])
        self.chains = program.chains[self.selected] / F
        self.mass = program.mass[self.selected]
        # Unselective turnover within a cohort samples the present protein
        # stock. The usual intrinsic decay weights apply to basal loss only.
        counts = np.zeros((len(CLIENTS), len(AA)))
        missing = np.zeros(len(CLIENTS))
        for m in members():
            if m.cohort in CLIENTS:
                i = CLIENTS.index(m.cohort)
                if m.counts is None:
                    missing[i] += m.copies * m.length
                else:
                    counts[i] += m.copies * m.counts
        counts += missing[:, None] * (counts.sum(axis=0) / counts.sum())
        self.substrate = (counts / counts.sum(axis=1, keepdims=True)) * (
            self.chains * program.length[self.selected]
        )[:, None]
        gene = site_members(program)
        self.indices = [program.names.index(gene[k].cohort) for k in PROTEINS]
        self.reference = np.array([gene[k].copies * program.c.size_scale for k in PROTEINS])
        self.complex = min(self.reference[3:])
        self.relaxation = log(2.0) / policy.induction_half_h

    def flux(self, protein, activity, sensed, leucine, target, cyt_atp, whole_pl):
        active = np.maximum(0.0, protein * activity)[self.indices] * self.reference
        sesn, atg7, atg3 = active[:3]
        atg7 *= self.policy.atg7_activity
        # Minimal ATG12-ATG5-ATG16L1 units for the human lipidation
        # system (PMC5450658, PMC7032593). Ignore higher oligomerization.
        # The activity transfer absorbs assembly, lysosomal delivery,
        # endogenous protease activity and subsequent free-AA release.
        complex_copies = min(active[3:])
        capacity = min(
            atg7 / self.reference[1], atg3 / self.reference[2], complex_copies / self.complex
        )
        kd = KD_MM * whole_pl
        leucine = max(0.0, leucine)
        baseline = target[L] / (kd + target[L])
        unbound = max(0.0, 1 - leucine / (kd + leucine) / baseline)
        drive = min(1.0, unbound * sesn / self.reference[0])
        # The signal is an activity fraction, not a molecular stock.
        # The 0.5 mM ATP access scale is the same assumption as clearance.
        energy = min(1.0, max(0.0, cyt_atp) / (0.5 * whole_pl))
        k = self.policy.induced_loss_h * min(1.0, max(0.0, sensed)) * energy * capacity
        lost = k * np.maximum(0.0, protein[self.selected])
        residues = lost @ self.substrate
        chains = lost @ self.chains
        # MAR05259 uses one ATP per scission. Transfer that energetic
        # proxy to effective intracellular processing without adding an
        # albumin turnover or changing these cohorts' residue mixture.
        atp = self.policy.bulk_atp_per_bond * (residues.sum() - chains)
        return Bulk(
            dict(zip(CLIENTS, lost, strict=True)),
            residues,
            chains,
            lost @ self.mass,
            atp,
            sesn,
            atg7,
            complex_copies,
            drive,
            self.relaxation * (drive - sensed),
        )
