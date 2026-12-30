"""Commitment to irreversible protein loss, ATP use and release of residues.

The expression program retains its single degradation law. Retired chains
leave that active stock immediately. The fraction awaiting ubiquitination
and processing is no longer active but cannot yet supply new chains.
"""

from dataclasses import dataclass
from math import sqrt

import numpy as np

from .units import MOLECULES_PER_FMOL as F

# Constitutive core and regulatory particle proxies. Two copies of
# each alpha/beta chain per mature core, up to two 19S motors per core.
# See PMC2902798. Use measured core, ATPase, scaffold and lid subunits.
# PSMD5/9/10 are assembly factors. Assume small SEM1 is sufficient and
# optional ADRM1 is not obligatory for every reporter-like substrate.
CORE = tuple(f"PSM{k}{n}" for k in "AB" for n in range(1, 8))
CAP = tuple(f"PSMC{n}" for n in range(1, 7)) + tuple(
    f"PSMD{n}" for n in (1, 2, 3, 4, 6, 7, 8, 11, 12, 13, 14)
)
# Uba1-E2 transfer, human E1 with 11 human E2 paralogs. Mean of
# saturation kcats from PMID 22069333. No second UBA6 enzyme assumed.
TRANSFER_S = 4.0
UB_PER_CHAIN = 4.0  # assumed marker chain, recycle ubiquitin
# Fang et al., doi:10.7554/eLife.71911, Fig 3C-E, 5A. Purified human
# proteasome, disordered cyclinB reporter. Apparent substrate Km in
# nM. Use the turnover time of the 445 aa fusion to infer the overhead
# in addition to translocation. Apply per occupied end in a sensitivity
# model of the mixed proteome. Folded proteins need not have this speed.
KM_NM = 5.6
AA_PER_S = 10.5
OVERHEAD_S = 55.0 - 445.0 / AA_PER_S
AA_PER_ATP = 2.8


@dataclass(frozen=True)
class Processing:
    """All amounts per living cell in fmol or copies. All rates in fmol/h."""

    pending: np.ndarray
    pending_chains: float
    committed: np.ndarray
    committed_chains: float
    cleared: np.ndarray
    cleared_chains: float
    core_copies: float
    cap_copies: float
    active_ends: float
    occupied_ends: float
    uba1_sites: float
    atp_factor: float

    @property
    def processing(self):
        return self.cleared.sum() / AA_PER_ATP

    @property
    def tagging(self):
        # Ubiquitin activation (ATP -> AMP), doi:10.1073/pnas.1905488116. The return of ubiquitin is internal.
        return 2 * UB_PER_CHAIN * self.cleared_chains


class Clearance:
    """Reuse host synthesis, degradation and activity of each subunit."""

    def __init__(self, program, composition, policy):
        from .residues import site_members

        self.program = program
        self.composition = composition
        self.policy = policy
        self.chain_loss = program.chains * program.intrinsic / F
        gene = site_members(program)
        selected = (*CORE, *CAP, "UBA1")
        self.names = selected
        self.positions = [program.names.index(gene[k].cohort) for k in selected]
        self.copies = np.array(
            [
                program.chains[i]
                if gene[k].cohort in program.genes
                else gene[k].copies * program.c.size_scale
                for k, i in zip(selected, self.positions, strict=True)
            ]
        )

    def commit(self, protein):
        # The host assigns one intrinsic rate to each cohort. Only
        # cytosolically translated products enter this processing step.
        weights = np.maximum(0.0, protein) * self.chain_loss * self.policy.proteasome_fraction
        return (weights * self.program.length) @ self.composition.lost, weights.sum()

    def initial(self, protein):
        # Infer an initial waiting inventory from one nominal service time
        # of current commitments. This small additional pool lies outside
        # the active reference mass. Never add it again at a restart.
        residues, chains = self.commit(protein)
        seconds = OVERHEAD_S + residues.sum() / (AA_PER_S * chains) if chains else 0.0
        return np.r_[residues, chains] * (seconds / 3600.0)

    def flux(self, protein, activity, waiting, cyt_atp, whole_pl):
        amounts = np.maximum(protein * activity, 0.0)[self.positions] * self.copies
        cores = 0.5 * min(amounts[: len(CORE)])
        caps = min(amounts[len(CORE) : -1])
        # Optimistic assembly ceiling. A second cap can process a second
        # substrate. Its utilization and the assembled fraction are unknown.
        ends = min(2 * cores, caps) * self.policy.proteasome_activity
        uba1 = 0.5 * amounts[-1] * self.policy.uba1_activity
        committed, chains = self.commit(protein)
        pending, substrates = np.maximum(waiting[:-1], 0.0), max(0.0, waiting[-1])
        # Total quasi-steady complex in fmol. The extractable pool may
        # contain more enzyme than free substrate. Use the smaller root,
        # evaluated without subtracting two nearly equal quantities.
        sites = ends / F
        both = sites + substrates + KM_NM * whole_pl * 1.0e-6
        occupied = 2 * sites * substrates / (both + sqrt(max(0.0, both**2 - 4 * sites * substrates)))
        # Simple ATP availability floor relative to the 0.5 mM reporter
        # condition. It is not an estimated ATP Km. At zero ATP neither
        # activation nor ATP-driven translocation can proceed.
        energy = min(1.0, max(0.0, cyt_atp) / (0.5 * whole_pl))
        mean = pending.sum() / substrates if substrates else 0.0
        seconds = OVERHEAD_S + mean / AA_PER_S
        processed = energy * 3600 * min(occupied / seconds, uba1 * TRANSFER_S / (F * UB_PER_CHAIN))
        cleared = pending * (processed / substrates) if substrates else np.zeros_like(pending)
        return Processing(
            pending,
            substrates,
            committed,
            chains,
            cleared,
            processed,
            cores,
            caps,
            ends,
            occupied * F,
            uba1,
            energy,
        )
