"""Cytosolic aminoacyl-tRNA formation and amino-acid recovery.

Asn and Asp belong to asparagine.py. Gln and Glu free pools belong to
fuel.py. All other free pools and the charged subsets of the 18 remaining
tRNA families are owned here. His/Tyr carrier totals are the SAME pools as
the G/Q modification model. Modification and charging are orthogonal.
Mitochondrial translation and its tRNAs remain a separate boundary.

Program codon counts resolve His, Tyr, Asn and Asp for each cohort.
For other residues use the relative human proteome composition in
Hernández et al., Protein & Peptide Letters 15 (2008), Table 3, rescaled
to the remaining fraction in each cohort. This is a borrowed composition,
not a HeLa measurement or a sequence-specific estimate. The frozen codon
table contains only the four Q-sensitive pairs. Bulk and unassigned
cohorts retain the program's own estimates of those four fractions.

Human HARS1 apparent Km His 8 µM and tRNA 0.872 µM, PMID 29235198.
The other amino-acid half-points (0.1 mM), tRNA half-points (0.160 µM,
borrowed from human DARS1, PMID 19443655), ATP half-points (1 mM),
90% charging and 1/h deacylation are assumptions. Effective turnovers
are fitted to the reference residue demand and active enzyme amount.
These absorb access and missing kinetics and are not purified kcats.
Other tRNA amounts scale with reference residue demand, using the
combined measured His/Tyr pools as the scale. This assumes equal mean
carrier cycles and does not infer individual tRNA isoacceptor counts.

EPRS1 has separate Glu and Pro catalytic domains on one chain. Each
can work simultaneously, with the same chain abundance. FARSA/FARSB
form an alpha2-beta2 complex, with two catalytic alpha sites. One site
per matched alpha/beta pair is counted. Other homomers use one site
per chain. Multisynthetase-complex accessibility is unresolved.

UniProt P49588 (bl_cof_aars1), P49589 and P26639 annotate Zn binding.
Assume one retained Zn per AARS1/CARS1/TARS1 site and a common rapid
equilibrium. An illustrative local exchangeable Zn pool has 0.5 nM free
Zn and 0.025 nM common Kd at reference. Other zinc ligands are buffered
outside this pool. The site amount supplied for these three enzymes must
be ligand-eligible chains, before Zn loading. A fixed reference influx
replaces growth dilution; binding retains Zn and never spends it on
charging. These assumptions are replaceable, not measurements of free
HeLa Zn or exchange kinetics.

Initial Gly 9.8 mM is from a HeLa cytoplasmic preparation (PMID 9443077).
Ala 0.5 mM and the other unresolved free pools 0.5 mM are scenarios.
For each free pool, effective boundary uptake/export balances reference
charging, degradation recovery and dilution. Positive uptake assumes a
buffered external source. No transport protein is identified by it.
"""
from dataclasses import dataclass
import math

import numpy as np

from .decoding import TARGETS
from .energetics import MOLECULES_PER_FMOL
from .expression import CODES
from .turnover import GROWTH_H_INV


AMINO_ACIDS = tuple("AC EFGHIKLMPQRSTVWY".replace(" ", ""))
FREE = tuple(a for a in AMINO_ACIDS if a not in ("E", "Q"))
CHARGED = AMINO_ACIDS
CHARGED_START = len(FREE)
# The order is the same as the active chain mapping below.
GENES = (
    ("AARS1", "P49588"), ("CARS1", "P49589"), ("EPRS1", "P07814"),
    ("FARSA", "Q9Y285"), ("FARSB", "Q9NSD9"), ("GARS1", "P41250"),
    ("HARS1", "P12081"), ("IARS1", "P41252"), ("KARS1", "Q15046"),
    ("LARS1", "Q9P2J5"), ("MARS1", "P56192"), ("QARS1", "P47897"),
    ("RARS1", "P54136"), ("SARS1", "P49591"), ("TARS1", "P26639"),
    ("VARS1", "P26640"), ("WARS1", "P23381"), ("YARS1", "P54577"),
)
SITE = dict(zip(AMINO_ACIDS, (
    ("AARS1",), ("CARS1",), ("EPRS1",), ("FARSA", "FARSB"),
    ("GARS1",), ("HARS1",), ("IARS1",), ("KARS1",), ("LARS1",),
    ("MARS1",), ("EPRS1",), ("QARS1",), ("RARS1",), ("SARS1",),
    ("TARS1",), ("VARS1",), ("WARS1",), ("YARS1",),
), strict=True))
# Human proteome Table 3, Hernández et al. E and Q are included here
# as well as other amino acids. N/D are removed from the modeled demand.
HUMAN_FREQUENCY = dict(zip(
    tuple("ARNDCEQGHILKMFPSTWYV"),
    (8.0, 5.8, 3.2, 4.5, 2.1, 6.2, 5.0, 7.3, 2.2, 3.8,
     10.0, 5.0, 2.0, 3.2, 7.1, 9.0, 6.0, 1.2, 2.2, 6.2), strict=True))
CODE_TO_AA = {"His": "H", "Asn": "N", "Asp": "D", "Tyr": "Y"}
ZINC_AA = ("A", "C", "T")
ZINC_I = np.array([CHARGED.index(a) for a in ZINC_AA], dtype=np.intp)
STAGES = (*("free_" + a + "_fmol" for a in FREE),
          *("charged_" + a + "_fmol" for a in CHARGED), "local_zinc_fmol")


def saturation(x, k):
    x = np.maximum(0.0, x)
    return x / (k + x)


def residue_fractions(program):
    """Residues per encoded residue in each program cohort, in AA order."""
    all_aa = tuple("ACDEFGHIKLMNPQRSTVWY")
    result = np.zeros((len(program.names), len(all_aa)))
    exact = set()
    for j, codon in enumerate(CODES):
        aa = CODE_TO_AA[TARGETS[codon]]
        result[:, all_aa.index(aa)] += program.codons[:, j]
        exact.add(aa)
    rest = [i for i, aa in enumerate(all_aa) if aa not in exact]
    weights = np.array([HUMAN_FREQUENCY[all_aa[i]] for i in rest])
    result[:, rest] = np.maximum(0.0, 1.0 - result.sum(axis=1))[:, None] * weights / weights.sum()
    return result


@dataclass(frozen=True)
class ChargingFlux:
    dstate_h: np.ndarray
    atp_to_amp_fmol_h: float
    glutamine_correction_fmol_h: float
    glutamate_correction_fmol_h: float
    gln_demand_fmol_h: float
    glu_demand_fmol_h: float
    gln_recycle_fmol_h: float
    glu_recycle_fmol_h: float
    readouts: dict


class Charging:
    """One effective charged pool per amino acid and one shared local Zn pool."""

    stages = STAGES
    charged_start = CHARGED_START

    def __init__(self, program, cytosol_pl, *, trna_u, reference_u=None,
                 fuel_pl=None, reference_atp_mM=1.0, reference_gln_mM=11.3,
                 reference_glu_mM=22.2, charged_fraction=0.9, deacyl_h=1.0,
                 free_zinc_nM=0.5, zinc_kd_nM=0.025, shared_zinc=False):
        self.program = program
        self.volume = float(cytosol_pl)
        self.fuel_pl = self.volume if fuel_pl is None else float(fuel_pl)
        positive = (self.volume, self.fuel_pl, reference_atp_mM, reference_gln_mM,
                    reference_glu_mM, charged_fraction, free_zinc_nM, zinc_kd_nM)
        if not all(math.isfinite(x) and x > 0 for x in positive) or charged_fraction >= 1:
            raise ValueError("Require positive volumes, concentrations and charging below one")
        if not math.isfinite(deacyl_h) or deacyl_h < 0:
            raise ValueError("Require nonnegative deacylation")
        if len(trna_u) != 4 or not all(math.isfinite(x) and x > 0 for x in trna_u):
            raise ValueError("Require four positive His/Asn/Asp/Tyr carrier pools")
        self.residue_fractions = residue_fractions(program)
        all_aa = tuple("ACDEFGHIKLMNPQRSTVWY")
        self.aa_columns = [all_aa.index(a) for a in CHARGED]
        self.fractions = self.residue_fractions[:, self.aa_columns]
        self.free_columns = [CHARGED.index(a) for a in FREE]
        self.q = CHARGED.index("Q")
        self.e = CHARGED.index("E")
        self.deacyl_h = float(deacyl_h)
        self.growth_ref = float(GROWTH_H_INV)
        self.ref_atp = float(reference_atp_mM)
        self.shared_zinc = bool(shared_zinc)
        self.stages = STAGES[:-1] if self.shared_zinc else STAGES
        self.ref_free = np.array([9.8 if a == "G" else 0.5 for a in FREE]) * self.volume
        self.ref_external = np.array([reference_gln_mM, reference_glu_mM]) * self.fuel_pl
        self.ref_demand = self._demand(program.budget_h)
        self.ref_recycle = self._demand(program.chains * program.intrinsic)
        # His and Tyr are fixed to the Q-modification carrier pools. The
        # remaining families use the same demand-to-pool ratio as H/Y.
        pools_u = np.array(self.ref_demand, copy=True)
        hi, ty = CHARGED.index("H"), CHARGED.index("Y")
        scale = (trna_u[0] + trna_u[3]) / (pools_u[hi] + pools_u[ty])
        pools_u *= scale
        pools_u[hi], pools_u[ty] = trna_u[0], trna_u[3]
        self.total = pools_u * self.volume / 1000.0
        self.ref_charged = self.total * charged_fraction
        self.zinc_kd = zinc_kd_nM * 1e-6 * self.volume
        self.ref_free_zinc = free_zinc_nM * 1e-6 * self.volume
        self.zinc_fraction = self.ref_free_zinc / (self.zinc_kd + self.ref_free_zinc)
        if reference_u is None:
            reference_u = {
                g: program.chains[program.names.index(g)] / program.c.copies_per_u
                for g, _ in GENES
            }
        self.reference_u = {g: float(reference_u[g]) for g, _ in GENES}
        if not all(math.isfinite(x) and x > 0 for x in self.reference_u.values()):
            raise ValueError("Positive reference synthetase amounts required")
        enzyme = self._sites(self.reference_u)
        self.ref_zinc = self.ref_free_zinc + float(enzyme[ZINC_I].sum()) * self.zinc_fraction
        enzyme[ZINC_I] *= self.zinc_fraction
        ref_all_free = self._all_free(self.ref_free, self.ref_external)
        self.aa_half = np.full(len(CHARGED), 0.100)
        self.aa_half[hi] = 0.008
        self.trna_half = np.full(len(CHARGED), 0.160)
        self.trna_half[hi] = 0.872
        factors = self._factors(ref_all_free, self.ref_charged, self.ref_atp)
        ref_charge = self.ref_demand + (self.deacyl_h + self.growth_ref) * self.ref_charged
        self.effective_kcat_s = ref_charge / (3600.0 * enzyme * factors)
        required = (ref_charge - self.ref_recycle - self.deacyl_h * self.ref_charged)
        required[self.free_columns] += self.growth_ref * self.ref_free
        self.boundary_in = np.maximum(0.0, required[self.free_columns])
        self.boundary_out = np.maximum(0.0, -required[self.free_columns])

    def _sites(self, active_u):
        scale = self.volume / 1000.0
        return np.array([
            min(max(0.0, float(active_u[g])) for g in SITE[a]) * scale
            for a in CHARGED
        ])

    def _demand(self, complete_h):
        return ((np.asarray(complete_h) * self.program.length) @ self.fractions
                / MOLECULES_PER_FMOL)

    def _all_free(self, free, external):
        amounts = np.empty(len(CHARGED))
        amounts[self.free_columns] = free / self.volume
        # The fuel model uses a larger accessible aqueous volume.
        amounts[self.q], amounts[self.e] = np.asarray(external) / self.fuel_pl
        return np.maximum(0.0, amounts)

    def _factors(self, aa_mM, charged, atp):
        uncharged_u = np.maximum(0.0, self.total - charged) * 1000 / self.volume
        return (saturation(aa_mM, self.aa_half) * saturation(atp, 1.0)
                * saturation(uncharged_u, self.trna_half))

    def _zinc(self, total, sites):
        # Solve total = free + sites*free/(Kd+free). The common Kd
        # gives a quadratic. The rational form avoids cancellation.
        total = max(0.0, float(total))
        b = self.zinc_kd + float(sites.sum()) - total
        root = math.sqrt(b * b + 4.0 * total * self.zinc_kd)
        free = (2.0 * total * self.zinc_kd / (root + b)
                if b >= 0 else (root - b) / 2.0)
        return free, free / (self.zinc_kd + free)

    def initial(self):
        zinc = [] if self.shared_zinc else [self.ref_zinc]
        return np.concatenate((self.ref_free, self.ref_charged, zinc)).copy()

    def availability(self, state):
        charged = np.maximum(0.0, np.asarray(state)[CHARGED_START:CHARGED_START + len(CHARGED)])
        return float(min(1.0, np.min(charged / self.ref_charged)))

    def flux(self, state, *, active_u, atp_mM, glutamine_fmol, glutamate_fmol,
             expr, growth_h, zinc_fraction=None):
        x = np.asarray(state)
        free = np.maximum(0.0, x[:CHARGED_START])
        charged = np.maximum(0.0, x[CHARGED_START:CHARGED_START + len(CHARGED)])
        sites = self._sites(active_u)
        if self.shared_zinc:
            if zinc_fraction is None or not 0 <= zinc_fraction <= 1:
                raise ValueError("Shared zinc occupancy must be supplied in [0, 1]")
            free_zinc = None
        else:
            if zinc_fraction is not None:
                raise ValueError("Enable shared zinc before supplying its occupancy")
            free_zinc, zinc_fraction = self._zinc(x[-1], sites[ZINC_I])
        sites[ZINC_I] *= zinc_fraction
        aa = self._all_free(free, [glutamine_fmol, glutamate_fmol])
        charge = 3600.0 * self.effective_kcat_s * sites * self._factors(aa, charged, atp_mM)
        demand = self._demand(expr.complete_h)
        recycle = self._demand(expr.retired_h)
        deacyl = self.deacyl_h * charged
        boundary = self.boundary_in - self.boundary_out * free / self.ref_free
        dfree = (-charge + recycle + deacyl)[self.free_columns] + boundary - growth_h * free
        dcharged = charge - demand - deacyl - growth_h * charged
        # All three local Zn ligands remain bound during catalysis.
        dzinc = [] if self.shared_zinc else [self.growth_ref * self.ref_zinc - growth_h * x[-1]]
        correction = charge - deacyl - demand
        amp = float(np.sum(charge - demand))
        return ChargingFlux(
            np.concatenate((dfree, dcharged, dzinc)), amp,
            float(correction[self.q]), float(correction[self.e]),
            float(demand[self.q]), float(demand[self.e]),
            float(recycle[self.q]), float(recycle[self.e]),
            {
                "charging_zinc_fraction": zinc_fraction,
                **({} if self.shared_zinc else {
                    "charging_zinc_free_nM": free_zinc / self.volume * 1e6,
                    "charging_zinc_fmol": float(x[-1]),
                }),
                "charging_atp_to_amp_adjustment_fmol_h": amp,
                "charging_total_fmol_h": float(charge.sum()),
                "charging_demand_fmol_h": float(demand.sum()),
                **{f"charging_{a}_fmol_h": float(charge[i]) for i, a in enumerate(CHARGED)},
                **{f"charging_{a}_fraction": float(charged[i] / self.total[i])
                   for i, a in enumerate(CHARGED)},
                **{f"charging_{a}_effective_kcat_s": float(self.effective_kcat_s[i])
                   for i, a in enumerate(CHARGED)},
            },
        )
