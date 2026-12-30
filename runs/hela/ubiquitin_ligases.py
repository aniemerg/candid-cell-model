"""Shared cullin-RING assemblies upstream of the HeLa proteasome.

The inventory retains complete protein-only SCF, CRL3 and CRL4 donor
rosters with exact frozen protein and positive single-gene RNA matches.
Each eligible subunit comes from the current HeLa delivered stocks. This
stateless projection returns ligase permissions for existing turnover
routes, and ATP-to-AMP and PPi from cullin neddylation only. Proteasome owns
substrate destruction and UBA1/ubiquitin charging. Stages are quasi-steady
assembly, neddylation, and recycling by COP9.
"""

from dataclasses import dataclass

import numpy as np

from .complex_rosters import Member, expressed, rosters


# Each CRL3 has two cullin-RING arms in the supported donors. Some CRL4
# entries also require DDA1, which is retained when the complete row matches.
CORE = {"CUL1": ("RBX1", "SKP1"), "CUL3": ("RBX1",),
        "CUL4A": ("RBX1", "DDB1"), "CUL4B": ("RBX1", "DDB1")}
CUL1 = ("CUL1", "Q13616")
CUL3 = ("CUL3", "Q13618")
RBX1 = ("RBX1", "P62877")
SKP1 = ("SKP1", "P63208")

# Native donors supplement receptors absent from the bl_cpx panel. The
# scaffold identities, not donor copies or cell starts, are reused. l09_spop
# cites CPX-2300 with two CUL3 arms, supported by purified 2:2 SPOP-CUL3
# domains (PMC2847577). l09_ube2m cites CPX-8107 for KEAP1. The KLHL12
# donor is assigned two arms by BTB/Kelch family analogy (PMC3616122).
SCF = (
    (("FBXW7", "Q969H0"), "l09_fbxw7"),
    (("FBXL15", "Q9H469"), "l09_fbxl15"),
    (("BTRC", "Q9Y297"), "l09_btrc"),
)
CRL3 = (
    (("KLHL15", "Q96M94"), "l05_b56b_klhl15"),
    (("KLHL12", "Q53G59"), "l09_pef1"),
    (("SPOP", "O43791"), "l09_spop"),
    (("KEAP1", "Q14145"), "l09_ube2m"),
)

# Keep the adaptor chosen by the existing proteasome client donor. DVL
# degradation uses the l09_klhl12 branch, distinct from its SEC31 marking.
# CRL4-DTL shares the core inventory but does not replace the modeled
# REGγ p21 route. FBXL5, FBXL7, GAN and KCTD17 lack exact frozen pairs.
CLIENT_ADAPTOR = {
    "MED13": "FBXW7", "CCNE1": "FBXW7", "MYC": "FBXW7",  # l04_med13_loss, l09_fbxw7
    "SMURF1": "FBXL15",  # PMID 21572392
    "DEPTOR": "BTRC",  # l09_deptor, PMID 22017877
    "PPP2R5B": "KLHL15",  # PMID 23135275, cultured cell degradation
    "DVL1": "KLHL12", "DVL2": "KLHL12", "DVL3": "KLHL12",  # l09b_klhl12_dvl1, l09_klhl12
    "GLI3": "SPOP",  # l09_gli3_spop_loss, PMID 19955409
    "NFE2L2": "KEAP1",  # l09_keap1, PMC479737
}

# l10b_e1_ube2m (Reactome R-HSA-8951751) couples NAE1/UBA3 and UBE2M
# to CUL1/3/4-RBX1 activation. l09_cops5 and l09_crl4_csn supply the COP9
# return step. COPS7A and COPS7B occupy the same CSN7 position and have
# overlapping cullin deneddylation activity (PMID 33503427).
NEDDYLATION = (("NEDD8", "Q15843"), ("NAE1", "Q13564"), ("UBA3", "Q8TBC4"), ("UBE2M", "P61081"))
CSN = (("GPS1", "Q13098"), ("COPS2", "P61201"), ("COPS3", "Q9UNS2"), ("COPS4", "Q9BT78"),
       ("COPS5", "Q92905"), ("COPS6", "Q7L5N1"), ("COPS8", "Q99627"))
CSN7 = (("COPS7A", "Q9UBW8"), ("COPS7B", "Q9H9Q2"))


@dataclass(frozen=True)
class Assembly:
    source: str
    members: tuple[Member, ...]
    cullin: str
    receptor: str


def _inventory(frozen):
    inventory = []
    for row in rosters():
        if row.status != "resolved" or row.chemicals or not row.matches(frozen):
            continue
        genes = {m.gene for m in row.members}
        cullins = genes & CORE.keys()
        if len(cullins) != 1:
            continue
        cullin = next(iter(cullins))
        core = {cullin, *CORE[cullin]}
        if not core <= genes:
            continue
        receptors = genes - core - {"DDA1"}
        if len(receptors) == 1 and row.name.startswith(("SCF ", "CRL3 ", "CRL4-")):
            inventory.append(Assembly(row.cpx, row.members, cullin, next(iter(receptors))))
    present = {(entry.cullin, entry.receptor) for entry in inventory}
    for options, scaffold, copies in ((SCF, (CUL1, RBX1, SKP1), 1), (CRL3, (CUL3, RBX1), 2)):
        for receptor, source in options:
            cullin = scaffold[0][0]
            if (cullin, receptor[0]) not in present and all(frozen.get(g) == a for g, a in (*scaffold, receptor)):
                members = tuple(Member(g, a, copies) for g, a in (*scaffold, receptor))
                inventory.append(Assembly(source, members, cullin, receptor[0]))
    return tuple(inventory)


FROZEN = expressed()
ASSEMBLIES = _inventory(FROZEN)
GENES = tuple(sorted({(m.gene, m.accession) for row in ASSEMBLIES for m in row.members}
                     | {(g, a) for g, a in (*NEDDYLATION, *CSN, *CSN7) if FROZEN.get(g) == a}))


@dataclass(frozen=True)
class Parameters:
    enabled: bool = True
    # Replaceable effective kinetics with U projected onto cytosolic volume.
    # 2/(U h) drives neddylation by free NEDD8 and accessible unmodified
    # arms. 2/h is a deneddylation hazard at saturating assembled CSN.
    # These are low effective rates for the mixed live pathway, not in-vitro
    # catalytic constants or an inference of measured HeLa cycling.
    neddylation_per_u_h: float = 2.0
    deneddylation_h: float = 2.0
    enzyme_half_u: float = 0.30
    atp_half_mM: float = 0.20


@dataclass(frozen=True)
class Flux:
    client_relative: dict[str, float]
    atp_to_amp_fmol_h: float
    ppi_released_fmol_h: float
    readouts: dict[str, float]


class Ligases:
    """Use `.flux(active_u, atp_mM=...)` before proteasome demand allocation.

    The result maps substrate gene to a reference-relative ligase factor.
    Replace that substrate's previous adaptor-only gate. The downstream
    proteasome still caps the realized degradation request. Entries absent
    from the result retain their previous gate. The ATP and PPi outputs are
    fmol per live cell per hour for the cytosolic energy and PPi ledgers.
    """

    stages = ()

    def __init__(self, reference_u, *, cytosol_pl, reference_atp_mM, parameters=Parameters()):
        self.p = parameters
        self.fmol_per_u = cytosol_pl / 1000.0
        self.rows = tuple(row for row in ASSEMBLIES if all(m.gene in reference_u for m in row.members))
        self.genes = tuple(gene for gene, _ in GENES)
        self.counts = np.zeros((len(self.rows), len(self.genes)))
        self.arms = np.zeros(len(self.rows))
        self.keap1 = np.array([row.receptor == "KEAP1" for row in self.rows], dtype=bool)
        index = {gene: i for i, gene in enumerate(self.genes)}
        for i, row in enumerate(self.rows):
            for member in row.members:
                self.counts[i, index[member.gene]] = member.copies
                if member.gene == row.cullin:
                    self.arms[i] = member.copies
        self.required = self.counts > 0.0
        receptors = tuple(sorted(set(CLIENT_ADAPTOR.values())))
        self.clients = tuple(CLIENT_ADAPTOR)
        self.receptors = receptors
        self.receptor_rows = np.array([[row.receptor == g for row in self.rows] for g in receptors], dtype=float)
        self.client_index = np.array([receptors.index(CLIENT_ADAPTOR[g]) for g in self.clients], dtype=int)
        ref_activity, ref_cost, _ = self._activity(reference_u, reference_atp_mM)
        self.reference_activity = ref_activity[self.client_index]
        self.reference_atp_to_amp_fmol_h = ref_cost if self.p.enabled else 0.0

    def _activity(self, active_u, atp_mM):
        p = self.p
        amounts = np.maximum(0.0, np.array([active_u.get(g, 0.0) for g in self.genes]))
        available = dict(zip(self.genes, amounts, strict=True))
        room = np.divide(amounts, self.counts, out=np.full_like(self.counts, np.inf), where=self.required)
        demand = room.min(axis=1) if self.rows else np.empty(0)
        higher = self.counts.T @ demand
        supply_fraction = np.minimum(1.0, np.divide(amounts, higher, out=np.ones_like(amounts), where=higher > 0.0))
        # Proportional reservation applies the smallest grant per row.
        # This conservative static allocation can leave unused stock when
        # two different cores constrain overlapping rosters. Each row binds
        # exactly the annotated multiplicities, including alternate CUL4
        # cores sharing the same DDB1 and the same receptor amounts.
        grant = np.where(self.required, supply_fraction, 1.0).min(axis=1) if self.rows else np.empty(0)
        assembled = grant * demand
        total_arms = float(assembled @ self.arms)
        nedd8 = float(available.get("NEDD8", 0.0))
        conjugase = min(available.get(g, 0.0) for g in ("NAE1", "UBA3", "UBE2M"))
        csn = min(*(available.get(g, 0.0) for g, _ in CSN), sum(available.get(g, 0.0) for g, _ in CSN7))
        atp = max(0.0, atp_mM)
        on = p.neddylation_per_u_h * conjugase / (conjugase + p.enzyme_half_u) * atp / (atp + p.atp_half_mM)
        off = p.deneddylation_h * csn / (csn + p.enzyme_half_u)
        # One NEDD8 per cullin arm (PMID 18805092, PMC8096640). For the
        # total modified arms M, solve on*(arms-M)*(NEDD8-M) = off*M.
        # One return frees one NEDD8. At steady state charging pays one
        # ATP-to-AMP + PPi per balanced forward flux. No net NEDD8 is lost.
        linear = on * (total_arms + nedd8)
        denominator = linear + off + np.sqrt((on * (total_arms - nedd8)) ** 2 + off * (2.0 * linear + off))
        modified = min(total_arms, nedd8, 2.0 * on * total_arms * nedd8 / denominator) if denominator else 0.0
        fraction = modified / total_arms if total_arms else 0.0
        # l09_ube2m assumes both KEAP1 arms modified. Other complexes get
        # one factor of mean active arm fraction, calibrated at reference.
        catalytic = assembled * fraction * np.where(self.keap1, fraction, 1.0)
        activity = self.receptor_rows @ catalytic
        reads = {"crl_assemblies": float(len(self.rows)), "crl_assembled_u": float(assembled.sum()),
                 "crl_cullin_arms_u": total_arms, "crl_neddylated_arms_u": modified,
                 "crl_free_nedd8_u": max(0.0, nedd8 - modified), "crl_cop9_u": float(csn)}
        return activity, float(off * modified * self.fmol_per_u), reads

    def flux(self, active_u, *, atp_mM):
        if not self.p.enabled:
            return Flux({}, 0.0, 0.0, {})
        activity, cost, reads = self._activity(active_u, atp_mM)
        relative = {gene: float(activity[i] / ref) for gene, i, ref in
                    zip(self.clients, self.client_index, self.reference_activity, strict=True) if ref > 0.0}
        reads.update({f"crl_{gene}_relative": value for gene, value in relative.items()})
        return Flux(relative, cost, cost, reads)
