"""Named, per-living-cell hourly boundary between expression and metabolism."""

import csv
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite

import numpy as np

from .autophagy import Bulk
from .clearance import Processing
from .genome_input import LIPIDS, basal
from .kinetics import SCENARIOS
from .network import (
    BATH,
    CDP_CHO,
    CHARGING,
    CHO,
    CTP,
    DNA_STORE,
    DRY_PG,
    GSH,
    NA,
    NAMES,
    NR,
    PC,
    PCHO,
    REUSE,
    RNA_STORE,
    STORES,
    J,
    R,
)
from .units import AA, DATA, INDEX
from .units import MOLECULES_PER_FMOL as F

# Per-cell NMP equivalents, 330 and 310 g/mol average RNA/DNA repeat.
# Ambion HeLa table linked in network.py. The mass anchors come from
# different preparations than the host, not an imposed biomass equation.
RNA_TOTAL = 30.0 / 0.330
DNA_PER_BIRTH = 15.0 / 0.310
# GRCh38 human nuclear GC 40.9%, Piovesan et al., PMID 30813969.
# Use complement symmetry. This transfers the base mixture, not ploidy,
# of a normal reference to the modeled HeLa DNA requirement.
DNA_MIX = np.array([0.2955, 0.2045, 0.2045, 0.2955])  # A,C,G,T
# ER and Golgi area from two HeLa cells, as summarized at
# https://pmc.ncbi.nlm.nih.gov/articles/PMC10418177/ (Size and architecture).
# 0.6 nm^2/lipid, two leaflets, 50% PC (assumed), 1.45x for other
# membranes (assumed). This is a target amount of PC equivalents only.
ORGANELLE_PC = (9150 + 730) * 2e6 / 0.6 * 0.5 / F
# Use the per-cell PC estimate in Guy & Murray Table 3 (9.04 fmol,
# independent HeLa diacyl lipidomics 9.675, Kjellberg et al. Table S3).
# See choline_data/. The alternative mass-normalized transfer
# uses HeLa lipid phosphorus (135 nmol/mg protein) and 55.5 mol% PC in
# Hermansson et al. 2016, Table 1, doi:10.1016/j.bbalip.2016.06.007.
# Approximate one P per lipid and 250 pg protein per reference cell.
# The apparent labeled headgroup loss (8.5 h half-time) also includes
# dilution and remodeling. The net replacement rate remains uncertain.
PC_PROTEIN = 135 * 0.555 * 0.250
PC_GEOMETRY = ORGANELLE_PC * 1.45
PC_LOSS_H = 0.005  # assumed net damage/replacement after lipid reuse, h^-1
RNA_LOSS_H = 0.012  # assumed other RNA loss (tRNA, small and noncoding RNA)
# New stocks exclude both host pools. Never advance a shadow Gln/Glu stock.
EXTRA = tuple(a for a in AA if a not in "QE")
POOLS = np.array([INDEX[k] for k in EXTRA])
CLIENTS = (
    "protein",
    "messages",
    "birth",
    "rna_renewal",
    "membrane_repair",
    "ASCT2",
    "endocytosis",
    "lysosome",
)
PROTEIN, MESSAGE, BIRTH, RENEWAL, REPAIR, EXCHANGE, ENDOCYTOSIS, DIGEST = range(
    NA, NA + len(CLIENTS)
)
JOBS = slice(NA, NA + len(CLIENTS))
NX = JOBS.stop + NR
SUPPLY = slice(JOBS.stop, NX)
FEEDS = np.array(
    [
        J[x]
        for x in (
            "rC",
            "rG",
            "rU",
            "dA",
            "dC",
            "dG",
            "dT",
            "Cho_entry",
            "PCho",
            "CDP_Cho",
            "GSH_make",
        )
    ]
)


@dataclass(frozen=True)
class Policy:
    """All capacities and feedback time scales here are scenarios."""

    genome: bool = True
    ecmodel: bool = True
    glycan_assay: bool = True
    release_glycan_rules: bool = False
    # Activity of the DPM1/DPM3 pair relative to the complete complex.
    # Maeda et al., Fig. 7, human transfectants in Lec15, PMC212771.
    dpm_pair: float = 0.1
    allow_charge_residuals: bool = False
    lipid_profile: str = "hela"
    enzyme_fractions: str = ""
    # Assumptions on missing active stock and kinetics, never new mass.
    unassigned_enzymes: float = 0.05
    unspecified_kcat: float = 20.0
    # Detected sites only. Midpoint of an unresolved 0–1 occupancy
    # interval. Report both limits separately, never a fit.
    glycan_occupancy: float = 0.5
    extra_glycans_per_aa: float = 0.0
    membrane_complement: float = 1.0
    coenzyme_scale: float = 1.0
    # HeLa 1 h retained fluid tracer minus cold background, 27-7.1 fL/h
    # (Goldmacher Table II, doi:10.1083/jcb.102.4.1312). The fraction
    # reaching a degradable lysosome and its half-time are assumed.
    fluid_pl_h: float = 0.0199
    albumin_capture: float = 0.5
    albumin_half_h: float = 1.0
    # Effective downhill lysosomal proton clearance, whole cell.
    # Use the upper end of the order-of-magnitude estimate in
    # PMC9236176. The molecular identity and available fraction are
    # unresolved (PMC13023085). Never an ATP source.
    lysosomal_protons_s: float = 1.0e5
    # The median HeLa broad-starvation increment is 0.009/h. Transfer
    # the midpoint of the 30–40% single-Leu share in C2C12 myotubes
    # (Mordier et al., doi:10.1074/jbc.M003633200). See autophagy/.
    # The induction half-time and endogenous processing cost are assumptions.
    induced_loss_h: float = 0.009 * 0.35
    induction_half_h: float = 0.25
    atg7_activity: float = 1.0
    bulk_atp_per_bond: float = 1.0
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
    formate_share: float = 0.0
    # Zhao et al., doi:10.1073/pnas.1521919112, Fig 1 and SI Table S1:
    # >=2/3 long-lived loss was proteasome-mediated in tested mammalian
    # systems. Borrow for HeLa cytosolic translation products. No change
    # to the host's turnover rates or addition of independent proteolysis.
    proteasome_fraction: float = 2 / 3
    proteasome_activity: float = 1.0
    uba1_activity: float = 1.0
    lat_activity: float = 1.0
    lars_assay: str = "rapid"
    lars_activity: float = 1.0
    synthetase_activity: float = 1.0
    asct_activity: float = 1.0
    carrier_activity: float = 1.0
    nucleotide_activity: float = 1.0
    # Hiatt, doi:10.1172/JCI103540, HeLa RNA ribose labeling favors
    # the nonoxidative route. Assume a 60% preference when feasible,
    # not a measured fraction. Oxidation can cover unmet TKT supply.
    nonoxidative_share: float = 0.6
    tkt_activity: float = 1.0
    membrane_activity: float = 1.0
    # Synchronized HeLa cells increase FA synthesis at mitotic exit,
    # even with exogenous FA (PMC3979921). This does not measure an
    # obligatory fraction. Use half the chains for expansion as an
    # illustrative allocation. Vary it from zero to one independently.
    lipogenesis: float = 0.5
    fasn_activity: float = 1.0
    nnt_activity: float = 1.0
    # Lu et al. JCI 1996, doi:10.1172/JCI118571, vehicle/SAC HeLa.
    # Measured cell + medium total after a short efflux assay,
    # 22.9 nmol / million cells, transferred as a starting amount.
    # A one-hour 3% release approximates first-order efflux. Both the
    # buffer and sulfur pretreatment differ from this ongoing culture.
    gsh_fmol: float = 22.9
    gsh_efflux_h: float = 0.03
    gcl_activity: float = 1.0
    glul_activity: float = 1.0
    pc_source: str = "cell"
    pc_loss_h: float = PC_LOSS_H
    reserve_scale: float = 1.0
    # Human-GEM lists more LAT counter-substrates than are established
    # in the modeled HeLa preparation. Turn them on only as a sensitivity.
    additional_donors: bool = False
    parallel_carriers: bool = True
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
        if self.lipid_profile not in LIPIDS:
            raise ValueError("Unknown lipid mixture")
        if not self.genome and self.enzyme_fractions:
            raise ValueError("Individual genome activities require the full network")
        if self.lars_assay not in ("rapid", "slow"):
            raise ValueError("Unknown LARS1 assay")
        if self.pc_source not in ("protein", "cell", "geometry"):
            raise ValueError("Unknown PC estimate")
        if self.kinetics not in SCENARIOS:
            raise ValueError("Unknown enzyme capacity scenario")
        if self.selection not in ("economy", "spare_gln") or self.pool_source not in (
            "low",
            "s3",
        ):
            raise ValueError("Unknown routing rule or starting pool source")
        for k, v in vars(self).items():
            if not isinstance(v, str) and (not isfinite(v) or v < 0):
                raise ValueError(f"Invalid {k}")
        if (
            min(
                self.buffer_h,
                self.albumin_half_h,
                self.induction_half_h,
                self.restore_h,
                self.dry_pg,
                self.reserve_scale,
                self.unspecified_kcat,
            )
            <= 0
            or max(
                self.recycling,
                self.albumin_capture,
                self.atg7_activity,
                self.dpm_pair,
                self.unassigned_enzymes,
                self.glycan_occupancy,
                self.rna_recycling,
                self.formate_share,
                self.nonoxidative_share,
                self.lipogenesis,
                self.proteasome_fraction,
                self.proteasome_activity,
                self.uba1_activity,
                self.reassign_cyt,
                self.reassign_matrix,
                self.reassign_glu,
            )
            > 1
        ):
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
        values = {
            row["proteinogen_code"] or "CySS": float(row["nominal_extracellular_dmem_uM"] or 0)
            / 1000
            for row in measurements()
        }
        values.pop("Q")
        values.update(Cho=0.0286, FA=0.10)
    elif recipe == "f12":
        # Approximate comparator for unspecified Sigma DMEM/F12. Borrow
        # Gibco 11320 in mM, https://www.thermofisher.com/us/en/home/technical-resources/media-formulation.55.html
        # Study-specific leucine is supplied separately. FA as above.
        values = dict(
            G=0.25,
            A=0.05,
            R=0.699,
            N=0.05,
            D=0.05,
            C=0.09977,
            CySS=0.09997,
            E=0.05,
            H=0.1499,
            I=0.4158,
            L=0.45076,
            K=0.49863,
            M=0.1157,
            F=0.21503,
            P=0.15,
            S=0.25,
            T=0.44916,
            W=0.04422,
            Y=0.21375,
            V=0.45171,
            Cho=0.06414,
            FA=0.10,
        )
    else:
        raise ValueError(recipe)
    values["GSH"] = values["NH3"] = 0.0
    values.update(basal(recipe))
    values.update(overrides)
    if set(values) != set(BATH) or not all(isfinite(v) and v >= 0 for v in values.values()):
        raise ValueError("Unknown nutrient or invalid concentration")
    return np.array([values[k] for k in BATH])


def starting_pools(whole_pl, source):
    levels = {
        r["proteinogen_code"]: float(r["hela_whole_cell_mean_uM"]) / 1000
        for r in measurements()
        if r["hela_whole_cell_mean_uM"]
    }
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


@lru_cache(maxsize=1)
def choline_pools():
    # Guy & Murray, Cancer Res. 1982 Table 3, matched 2 h vehicle
    # control. See choline_data/README.md for amounts and uncertainty.
    with (DATA / "choline_data/hela_pools.csv").open() as f:
        return {
            r["abbreviation"]: float(r["fmol_per_cell"])
            for r in csv.DictReader(f)
            if r["condition"] == "2 h vehicle control"
        }


def soluble_stores(whole_pl, size, policy):
    # Røst et al. (doi:10.3390/metabo10020074), Table S2. Five HeLa S3
    # extracts under high glucose. Use total concentrations as accessible
    # concentrations. Micromolar times pL / 1000 gives fmol per cell.
    with (DATA / "nucleotide_data/rost2020_hela_s3_nucleotide_pools.csv").open() as f:
        rows = list(csv.DictReader(f))
    nt = [np.mean([float(r[name + "_uM"]) for r in rows]) * whole_pl / 1000 for name in STORES[:7]]
    amount = choline_pools()
    soluble = np.array([*nt, *(amount[k] * size for k in ("Cho", "PCho", "CDP-Cho"))])
    return np.r_[soluble * policy.reserve_scale, policy.gsh_fmol * size]


@dataclass(frozen=True)
class Production:
    """Map new synthesis, consumption, turnover and storage onto one set of jobs."""

    paths: np.ndarray
    use: np.ndarray
    target: np.ndarray
    restoration: np.ndarray
    growth: float

    def needs(self, x, *, prelimit=True):
        """Current production request, including dilution of stored material.

        Upstream requests are tied to realized downstream fluxes. Each
        PC consumes a CDP-choline and releases one CMP recharged to CTP.
        Each new CDP-choline costs one CTP. Net cytidine follows the
        actual difference, including deficits or accumulation in transit.
        """
        flow = self.use @ x
        flow += self.restoration + (self.growth * x[BIRTH]) * self.target
        pc = self.paths[PC] @ x
        flow[CDP_CHO] = max(0.0, flow[CDP_CHO] + pc)
        cct = min(flow[CDP_CHO], x[SUPPLY][CDP_CHO]) if prelimit else flow[CDP_CHO]
        flow[PCHO] = max(0.0, flow[PCHO] + cct)
        flow[CHO] += min(flow[PCHO], x[SUPPLY][PCHO]) if prelimit else flow[PCHO]
        flow[CTP] += cct - pc
        return np.maximum(flow, 0.0)


@dataclass(frozen=True)
class Requests:
    # fmol of residues or incorporated nucleotides per living cell per h
    raw_aa: np.ndarray
    aa: np.ndarray  # after existing ATP and Gln/Glu saturation
    cyt_aa: np.ndarray  # cytosolic subset of aa for tRNA charging
    retired: np.ndarray  # before recovery, never includes growth
    returned: np.ndarray
    processing: float  # assigned proteasome ATP, fmol/cell/h
    tagging: float  # E1 high-energy phosphate equivalents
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
    ups: Processing
    bulk: Bulk
    glycan_sites: float

    @property
    def liberated(self):
        return self.retired - self.ups.committed + self.ups.cleared

    @property
    def retirement_cost(self):
        return self.processing + self.tagging + self.bulk.atp

    @property
    def growth(self):
        return max(0.0, (self.new_pg_h - self.loss_pg_h) / self.stock_pg)

    def conversion(self, stocks, target, restore_h, gsh_exit):
        # Only the residual noncoding RNA uses an equal-base prior.
        # Every structural RNA or DNA job consumes its substrates before
        # incorporation. Only structural adenine (rA) has no extra pool.
        rna = np.zeros((4, NX))
        rna[:, PROTEIN] = self.ribosomal
        rna[:, MESSAGE] = self.message
        rna[:, BIRTH] = self.other_growth / 4
        rna[:, RENEWAL] = self.other_renewal / 4
        use = np.zeros((NR, NX))
        use[RNA_STORE] = rna[1:]
        use[DNA_STORE, BIRTH] = self.dna * DNA_MIX
        b = np.zeros((len(NAMES), NX))
        b[:NA, :NA] = np.eye(NA)
        b[J["rA"]] = rna[0]
        b[CHARGING, PROTEIN] = self.cyt_aa
        b[FEEDS, np.arange(SUPPLY.start, NX)] = 1.0
        b[PC, BIRTH] = self.membrane
        b[PC, REPAIR] = self.repair
        restoration = (target - stocks) / restore_h
        restoration[GSH] += gsh_exit
        process = Production(b, use, target, restoration, self.growth)
        # Bound each reusable base by current intrinsic retirement. The
        # unneeded part is a sink, never stored without a debit.
        initial = np.ones(NX)
        initial[SUPPLY] = process.needs(initial, prelimit=False)
        wanted = b[R] @ initial
        share = np.divide(self.available_nmp, wanted, out=np.zeros(4), where=wanted > 0)
        b[REUSE] = b[R] * np.minimum(share, 1.0)[:, None]
        b[R] -= b[REUSE]
        # GART and ATIC require two formyl groups per de novo purine.
        formyl = 2 * (b[J["rA"]] + b[J["rG"]] + b[J["dA"]] + b[J["dG"]])
        b[J["formate_C1"]] = self.formate_share * formyl
        b[J["serine_C1"]] = formyl - b[J["formate_C1"]]
        return process, initial[SUPPLY]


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
    stocks: np.ndarray
    stock_target: np.ndarray
    lysosomal_albumin: float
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
    f6p: float
    dhap: float
    gap: float
    pg3: float
    nadh: float
    nad: float
    adenylate_kinase: float
    cyt_atp: float
    matrix_atp: float
    atp_made: float
    # Pre-allocation shuttle and effective host yield. Diverting matrix
    # NADH means relinquishing the corresponding O2 and ATP credit.
    shuttle_nadh: float
    atp_per_o2: float
    basal_cyt: float
    basal_matrix: float
    # The host reserves the remaining O2. The ubiquinol made by DHODH
    # can use a small part of that budget via the adapter.
    oxygen_used: float
    owner_scale: dict[str, float]


class Structure:
    def __init__(self, program, policy):
        from .residues import rna_counts

        self.r = program.names.index("ribosomal_proteins")
        messages, rrna = rna_counts()
        self.mrna_bases = np.array([messages[k] for k in program.names]) / F
        self.nt_per_message = self.mrna_bases.sum(axis=1)
        self.rrna_bases = program.particles * rrna / F
        self.rrna = self.rrna_bases.sum()
        self.size = program.c.size_scale
        self.other = (
            RNA_TOTAL * self.size - self.rrna - program.messages.copies @ self.nt_per_message
        )
        if self.other < 0:
            raise ValueError("Reference RNA mass insufficient for the selected ribosomes")
        self.pc = {
            "protein": PC_PROTEIN,
            "geometry": PC_GEOMETRY,
            "cell": choline_pools()["PC"],
        }[policy.pc_source] * self.size

    def requests(
        self,
        b,
        composition,
        protein,
        mt,
        speed,
        growth,
        transcribe,
        availability,
        other_rna,
        membrane,
        policy,
        message,
        decay,
        ups,
        bulk,
    ):
        cyt, matrix = composition.request(speed, growth)
        raw = cyt + matrix
        lost = composition.degradation(protein, mt) + bulk.residues
        # Remove all intrinsic losses immediately from active protein.
        # Only the non-UPS fraction and products already processed are
        # available for recovery on this step. Never recycle growth.
        available = lost - ups.committed + ups.cleared
        production = speed * b.reference_birth * availability
        birth = production @ b.mass + availability * (b.mt.intrinsic + growth) * b.mt_mass
        retired = (protein * b.intrinsic) @ b.mass + mt * b.mt.intrinsic * b.mt_mass + bulk.pg_h
        stock = protein @ b.mass + mt * b.mt_mass
        potential = max(0.0, (birth - retired) / stock)
        # Use actual upstream message recruitment, even when export is delayed.
        msg = (b.messages.birth_h * transcribe) @ self.mrna_bases
        rrna = self.rrna_bases * production[self.r]
        # Obtain the original template loss only. Intrinsic rRNA loss
        # follows the same particles. Death and growth never contribute.
        msg_loss = b.messages.rates(message, 0.0, transcribe, decay).degradation_h
        rna_loss = (
            msg_loss @ self.mrna_bases
            + self.rrna_bases * b.intrinsic[self.r] * max(0.0, protein[self.r])
            + RNA_LOSS_H * max(0.0, other_rna) / 4
        )
        # Renewal is independent of population expansion. An unmet repair
        # leaves a deficit in the same cell, with a 2 h restoration time.
        extra = max(0.0, RNA_LOSS_H * other_rna + 0.5 * (self.other - other_rna))
        repair = max(0.0, policy.pc_loss_h * membrane + 0.5 * (self.pc - membrane))
        return Requests(
            raw,
            raw * availability,
            cyt * availability,
            lost,
            available * policy.recycling,
            ups.processing,
            ups.tagging,
            birth,
            retired,
            stock,
            msg,
            rrna,
            rna_loss,
            rna_loss * policy.rna_recycling,
            policy.formate_share,
            self.other * potential,
            extra,
            DNA_PER_BIRTH * potential,
            self.pc * potential,
            repair,
            ups,
            bulk,
            float(speed @ composition.sites) * availability,
        )
