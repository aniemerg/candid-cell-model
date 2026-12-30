"""Named, per-living-cell hourly boundary between expression and metabolism."""
import csv
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite

import numpy as np

from .kinetics import SCENARIOS
from .network import BATH, DRY_PG, J, NAMES, NA, PC, R, D, REUSE
from .residues import AA, INDEX, DATA, MOLECULES_PER_FMOL as F, rna_counts

# Per-cell NMP equivalents, 330 and 310 g/mol average RNA/DNA repeat.
# Ambion HeLa table linked in network.py. The mass anchors come from
# different preparations than the host, not an imposed biomass equation.
RNA_TOTAL = 30.0 / 0.330
DNA_PER_BIRTH = 15.0 / 0.310
# GRCh38 human nuclear GC 40.9%, Piovesan et al., PMID 30813969.
# Use complement symmetry. This transfers the base mixture, not ploidy,
# of a normal reference to the modeled HeLa DNA requirement.
DNA_MIX = np.array([.2955, .2045, .2045, .2955])  # A,C,G,T
# ER and Golgi area from two HeLa cells, as summarized at
# https://pmc.ncbi.nlm.nih.gov/articles/PMC10418177/ (Size and architecture).
# 0.6 nm^2/lipid, two leaflets, 50% PC (assumed), 1.45x for other
# membranes (assumed). This is a target amount of PC equivalents only.
ORGANELLE_PC = (9150 + 730) * 2e6 / 0.6 * 0.5 / F
PC_PER_BIRTH = ORGANELLE_PC * 1.45
PC_LOSS_H = 0.005  # assumed net damage/replacement after lipid reuse, h^-1
RNA_LOSS_H = 0.012  # assumed other RNA loss (tRNA, small and noncoding RNA)
# New stocks exclude both host pools. Never advance a shadow Gln/Glu stock.
EXTRA = tuple(a for a in AA if a not in "QE")
POOLS = np.array([INDEX[k] for k in EXTRA])
CLIENTS = ("protein", "messages", "birth", "rna_renewal", "membrane_repair")
PROTEIN, MESSAGE, BIRTH, RENEWAL, REPAIR = range(NA, NA + len(CLIENTS))
NX = NA + len(CLIENTS)


@dataclass(frozen=True)
class Policy:
    """All capacities and feedback time scales here are scenarios."""
    # Righetti et al., doi:10.1016/S0021-9258(18)61865-4, HeLa:
    # inferred Leu reuse 81% by ferritin labeling vs ~40% assuming
    # a single free pool. Neither measures a universal salvage fraction.
    # Use 0.8 as an illustrative transfer and vary it independently.
    recycling: float = 0.8
    # Assumed share of degraded RNA directly available as 5′-monophosphate
    # equivalents. Exonucleases and lysosomes release different products.
    # No HeLa recovery fraction established. Vary independently of protein.
    # Background on lysosomal recovery: https://pmc.ncbi.nlm.nih.gov/articles/PMC12684396/
    rna_recycling: float = 0.5
    # Share of purine one-carbon donors imported as open formate.
    # At zero the measured/assumed serine pool pays this cost directly.
    formate_share: float = 0.
    # Zhao et al., doi:10.1073/pnas.1521919112, Fig 1 and SI Table S1:
    # >=2/3 long-lived loss was proteasome-mediated in tested mammalian
    # systems. Borrow for HeLa cytosolic translation products. No change
    # to the host's turnover rates or addition of independent proteolysis.
    proteasome_fraction: float = 2 / 3
    lat_activity: float = 1.0
    carrier_activity: float = 1.0
    nucleotide_activity: float = 1.0
    membrane_activity: float = 1.0
    # Human-GEM lists more LAT counter-substrates than are established
    # in the modeled HeLa preparation. Turn them on only as a sensitivity.
    additional_donors: bool = False
    selection: str = "economy"
    kinetics: str = "mixed"
    dry_pg: float = DRY_PG
    pool_source: str = "low"
    buffer_h: float = 0.25
    restore_h: float = 0.5
    # Split pre-existing background by capacity, rather than charging a
    # second maintenance and polymerization bill on top of the original.
    reassign_cyt: float = 0.10
    reassign_matrix: float = 0.03
    reassign_glu: float = 0.25

    def __post_init__(self):
        if self.kinetics not in SCENARIOS:
            raise ValueError("Unknown enzyme capacity scenario")
        if self.selection not in ("economy", "spare_gln") or self.pool_source not in ("low", "s3"):
            raise ValueError("Unknown routing rule or starting pool source")
        for k, v in vars(self).items():
            if not isinstance(v, str) and (not isfinite(v) or v < 0):
                raise ValueError(f"Invalid {k}")
        if min(self.buffer_h, self.restore_h, self.dry_pg) <= 0 or max(
            self.recycling, self.rna_recycling, self.formate_share, self.proteasome_fraction, self.reassign_cyt, self.reassign_matrix, self.reassign_glu
        ) > 1:
            raise ValueError("Check times, mass and fractions")


@lru_cache(maxsize=1)
def measurements():
    with (DATA / "transport_data/olive2019_free_amino_acids.csv").open() as f:
        return tuple(csv.DictReader(f))


def medium(recipe="dmem", **overrides):
    """Extracellular mM. The host retains glucose, Gln, pyruvate and lactate."""
    if recipe == "dmem":
        # Yoshida et al. Table 1, doi:10.1021/acssensors.9b02067.
        # Set unlisted additions to absent in this defined-bath scenario.
        # Choline 4 mg/L chloride, typical low-glucose DMEM. Serum
        # unesterified lipid is unknown, supply 0.10 mM FA equivalents.
        values = {row["proteinogen_code"] or "CySS":
                  float(row["nominal_extracellular_dmem_uM"] or 0) / 1000
                  for row in measurements()}
        values.pop("Q")
        values.update(Cho=0.0286, FA=0.10)
    elif recipe == "f12":
        # Approximate comparator for unspecified Sigma DMEM/F12. Borrow
        # Gibco 11320 in mM, https://www.thermofisher.com/us/en/home/technical-resources/media-formulation.55.html
        # Study-specific leucine is supplied separately. FA as above.
        values = dict(G=.25, A=.05, R=.699, N=.05, D=.05, C=.09977, CySS=.09997, E=.05,
                      H=.1499, I=.4158, L=.45076, K=.49863, M=.1157, F=.21503, P=.15,
                      S=.25, T=.44916, W=.04422, Y=.21375, V=.45171, Cho=.06414, FA=.10)
    else:
        raise ValueError(recipe)
    values.update(overrides)
    if set(values) != set(BATH) or not all(isfinite(v) and v >= 0 for v in values.values()):
        raise ValueError("Unknown nutrient or invalid concentration")
    return np.array([values[k] for k in BATH])


def starting_pools(whole_pl, source):
    levels = {r["proteinogen_code"]: float(r["hela_whole_cell_mean_uM"]) / 1000
              for r in measurements() if r["hela_whole_cell_mean_uM"]}
    # Reduced cysteine unquantified. Assume an amount equal to reduction of
    # the measured intracellular cystine (21 uM), no second cystine pool.
    levels["C"] = 2 * levels[""]
    if source == "s3":
        # Distinct high-glucose HeLa S3 sensitivity only, Røst Table S2.
        with (DATA / "transport_data/rost2020_hela_s3_free_amino_acids.csv").open() as f:
            for row in csv.DictReader(f):
                v = [float(r) for k, r in row.items() if k.endswith("_M") and r != "<LOQ"]
                if v and row["proteinogen_code"] in EXTRA:
                    levels[row["proteinogen_code"]] = float(np.mean(v)) * 1000
    return np.array([levels[a] for a in EXTRA]) * whole_pl


@dataclass(frozen=True)
class Requests:
    # fmol of residues or incorporated nucleotides per living cell per h
    raw_aa: np.ndarray
    aa: np.ndarray             # after existing ATP and Gln/Glu saturation
    retired: np.ndarray        # before recovery, never includes growth
    returned: np.ndarray
    processing: float          # assigned proteasome ATP, fmol/cell/h
    tagging: float             # E1 high-energy phosphate equivalents
    new_pg_h: float
    loss_pg_h: float
    stock_pg: float
    message: np.ndarray
    ribosomal: np.ndarray
    retired_rna: np.ndarray
    available_nmp: np.ndarray
    formate_share: float
    other_growth: float
    other_renewal: float
    dna: float
    membrane: float
    repair: float

    @property
    def retirement_cost(self):
        return self.processing + self.tagging

    @property
    def growth(self):
        return max(0., (self.new_pg_h - self.loss_pg_h) / self.stock_pg)

    def conversion(self):
        # Each non-protein process is one stoichiometrically tied job.
        # Only the residual noncoding RNA pool uses an equal-base prior.
        b = np.zeros((len(NAMES), NX))
        b[:NA, :NA] = np.eye(NA)
        b[R, PROTEIN] = self.ribosomal
        b[R, MESSAGE] = self.message
        b[R, BIRTH] = self.other_growth / 4
        b[R, RENEWAL] = self.other_renewal / 4
        # Each client may request at most its share of current matched
        # NMPs. A restricted client leaves unused salvage in the loss
        # stream. There is no anticipatory recovery or accumulation.
        wanted = b[R].sum(axis=1)
        share = np.divide(self.available_nmp, wanted, out=np.zeros(4), where=wanted > 0)
        b[REUSE] = b[R] * np.minimum(share, 1.)[:, None]
        b[R] -= b[REUSE]
        b[D, BIRTH] = self.dna * DNA_MIX
        # One formyl group for GART, another for ATIC. Recovered
        # purine rings do not pass through these steps a second time.
        formyl = 2 * (b[J["rA"]] + b[J["rG"]] + b[J["dA"]] + b[J["dG"]])
        b[J["formate_C1"]] = self.formate_share * formyl
        b[J["serine_C1"]] = formyl - b[J["formate_C1"]]
        b[PC, BIRTH] = self.membrane
        b[PC, REPAIR] = self.repair
        return b


@dataclass(frozen=True)
class Boundary:
    """Amounts in fmol/cell, rates in fmol/cell/h, enzyme sites in copies.

    Arrays use AA, BATH and Enzymes.names. Flux is positive into the cell.
    No well-level or per-second conversion belongs in the network solver.
    """
    time_h: float
    interval_h: float
    cells: float
    volume_ml: float
    whole_pl: float
    amino_pl: float
    medium_mm: np.ndarray
    gln_mm: float
    glucose_mm: float
    oxygen_mm: float
    pools: np.ndarray
    target: np.ndarray
    active: np.ndarray
    capacity: np.ndarray
    snat2: float
    request: Requests
    gln_transport: float
    gls: float
    aspartate: float
    deamination: float
    glu_boundary: float
    pyruvate_oxidized: float
    pyruvate: float
    g6p: float
    dhap: float
    pg3: float
    nadh: float
    nad: float
    adenylate_kinase: float
    cyt_atp: float
    matrix_atp: float
    atp_made: float
    basal_cyt: float
    basal_matrix: float
    # The host reserves the remaining O2. The ubiquinol made by DHODH
    # can use a small part of that budget via the adapter.
    oxygen_used: float


class Structure:
    def __init__(self, program):
        self.r = program.names.index("ribosomal_proteins")
        messages, rrna = rna_counts()
        self.mrna_bases = np.array([messages[k] for k in program.names]) / F
        self.nt_per_message = self.mrna_bases.sum(axis=1)
        self.rrna_bases = program.particles * rrna / F
        self.rrna = self.rrna_bases.sum()
        self.size = program.c.size_scale
        self.other = RNA_TOTAL * self.size - self.rrna - program.messages.copies @ self.nt_per_message
        if self.other < 0:
            raise ValueError("Reference RNA mass insufficient for the selected ribosomes")
        self.pc = PC_PER_BIRTH * self.size

    def requests(self, b, composition, protein, mt, speed, growth, transcribe, availability,
                 other_rna, membrane, policy, message, decay):
        raw = composition.request(speed, growth)
        lost = composition.degradation(protein, mt)
        # Processing of the existing intrinsic loss only. Human 26S and
        # cyclinB reporter, 2.6–3 aa/ATP (Fang et al., Fig 5A,
        # doi:10.7554/eLife.71911). Transfer 2.8 to mixed substrates.
        # Four ubiquitins per tagged chain assumed. E1 consumes ATP to
        # AMP, two equivalents each (doi:10.1073/pnas.1905488116).
        # Other proteolysis, trafficking and extraction stay in background.
        tagged = np.maximum(protein, 0.) * b.intrinsic * b.chains * policy.proteasome_fraction / F
        processing = tagged @ b.length / 2.8
        tagging = 8. * tagged.sum()
        production = speed * b.reference_birth * availability
        birth = production @ b.mass + availability * (b.mt.intrinsic + growth) * b.mt_mass
        retired = (protein * b.intrinsic) @ b.mass + mt * b.mt.intrinsic * b.mt_mass
        stock = protein @ b.mass + mt * b.mt_mass
        potential = max(0., (birth - retired) / stock)
        # Use actual upstream message recruitment, even when export is delayed.
        msg = (b.messages.birth_h * transcribe) @ self.mrna_bases
        rrna = self.rrna_bases * production[self.r]
        # Obtain the original template loss only. Intrinsic rRNA loss
        # follows the same particles. Death and growth never contribute.
        msg_loss = b.messages.rates(message, 0., transcribe, decay).degradation_h
        rna_loss = (msg_loss @ self.mrna_bases
                    + self.rrna_bases * b.intrinsic[self.r] * max(0., protein[self.r])
                    + RNA_LOSS_H * max(0., other_rna) / 4)
        # Renewal is independent of population expansion. An unmet repair
        # leaves a deficit in the same cell, with a 2 h restoration time.
        extra = max(0., RNA_LOSS_H * other_rna + 0.5 * (self.other - other_rna))
        repair = max(0., PC_LOSS_H * membrane + 0.5 * (self.pc - membrane))
        return Requests(raw, raw * availability, lost, lost * policy.recycling,
                        processing, tagging, birth, retired, stock,
                        msg, rrna, rna_loss, rna_loss * policy.rna_recycling, policy.formate_share,
                        self.other * potential, extra, DNA_PER_BIRTH * potential,
                        self.pc * potential, repair)
