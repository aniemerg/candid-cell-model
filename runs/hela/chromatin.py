"""SC01 H3K27 competition on an explicit HeLa chromatin cohort.

The five histone states (unmodified, acetylated and three methyl levels)
partition the same K27 sites. Opening and compaction move the same mark
between access states. Writer, eraser and reader capacities are bounded
by delivered HeLa chain equivalents. Fast complex allocation and reader
binding do not introduce new synthesis, turnover, or transcription.

Native topology is in runs/acetylation.py, methylation.py, accessibility.py,
prc2_assembly.py, prc2_transfers.py and kdm6a_oxidation.py. The methionine
cycle bridges the live methionine, ATP and adenylate pools, and nuclear
acetylation draws on the shared soluble acetyl-CoA state. Soluble species
are exchangeable with cytosol. The combined cell supplies the MTR
methyl-THF and repair partition. Water, KDM6A iron/2-oxoglutarate,
total cobalamin and downstream gas and acetate clearance
are open boundaries. The modeled chromatin cohort identifies no loci.
"""

from dataclasses import dataclass, fields
import math

import numpy as np

from .energetics import MOLECULES_PER_FMOL


GENES = (
    ("CREBBP", "Q92793"), ("EP300", "Q09472"),
    ("EZH1", "Q92800"), ("EZH2", "Q15910"), ("EED", "O75530"),
    ("SUZ12", "Q15022"), ("RBBP4", "Q09028"), ("RBBP7", "Q16576"),
    ("EPOP", "A6NHQ4"), ("MTF2", "Q9Y483"), ("PHF19", "Q5T6S3"),
    ("HDAC1", "Q13547"), ("HDAC2", "Q92769"),
    ("MTA1", "Q13330"), ("MTA2", "O94776"), ("MTA3", "Q9BTC8"),
    ("CHD3", "Q12873"), ("CHD4", "Q14839"), ("MBD3", "O95983"),
    ("GATAD2A", "Q86YP4"), ("GATAD2B", "Q8WXI9"),
    ("KDM6A", "O15550"), ("KDM6B", "O15054"),
    ("BRD4", "O60885"), ("YEATS4", "O95619"), ("CDYL2", "Q8N8U2"),
    ("SMARCA4", "P51532"), ("BRD9", "Q9H8M2"),
    ("BICRA", "Q9NZM4"), ("BICRAL", "Q6AI39"),
    ("RNF2", "Q99496"), ("BMI1", "P35226"), ("CBX2", "Q14781"), ("PHC3", "Q8NDX5"),
    ("MAT2A", "P31153"), ("AHCY", "P23526"), ("ADK", "P55263"), ("MTR", "Q99707"),
)

# Frozen calibration/hela/frozen/abundance/copies.csv.gz input_copies.
# Each of these also has a positive exact ENCODE HeLa-S3 gene match.
# Use a finite effective boundary only if the caller omits that cohort.
BOUNDARY_COPIES = {
    "CREBBP": 9269.69396, "EP300": 7982.388452,
    "BRD4": 80746.37291, "EPOP": 6169.1716,
}
MARKS = ("bare", "ac", "me1", "me2", "me3")
BARE, AC, ME1, ME2, ME3 = range(len(MARKS))
CLOSED, OPEN = 0, 1
HISTONES = len(MARKS) * 2
STAGES = (*(f"h3k27_{mark}_{access}_fmol" for access in ("closed", "open") for mark in MARKS),
          "sam_fmol", "sah_fmol", "adenosine_fmol", "homocysteine_fmol",
          "adenyl_growth_exchange_fmol")
SAM, SAH, ADO, HCY, ADENYL_EXCHANGE = range(HISTONES, len(STAGES))
METHYL_FROM = np.array([BARE, ME1, ME2], dtype=np.intp)
METHYL_TO = np.array([ME1, ME2, ME3], dtype=np.intp)


@dataclass(frozen=True)
class Parameters:
    # HeLa is aneuploid (Adey et al., doi:10.1038/nature12064). Use a
    # 9 Gb representative G1 DNA scale and the 183 bp HeLa nucleosome
    # repeat (Lohr et al. as cited in PMC6233054). Track one tail per
    # nucleosome for a 5% illustrative cohort of the possible positions.
    genome_bp: float = 9e9
    repeat_bp: float = 183.0
    cohort_fraction: float = 0.05
    initial_open_fraction: float = 0.25
    scaffold_turnover_h: float = 0.01
    boundary_access: float = 1.0
    # Occupancy and turnover proxies for this cohort. Rates are effective
    # per available enzyme/site and include missing recruitment and ligands.
    initial_sam_mM: float = 0.050
    initial_sah_mM: float = 0.004
    initial_ado_mM: float = 0.0005
    initial_hcy_mM: float = 0.003
    acetyl_writer_h: float = 60.0
    nurd_site_h: float = 0.9
    prc2_writer_h: float = 100.0
    kdm6a_h: float = 180.0
    kdm6b_h: float = 180.0
    gbaf_open_h: float = 240.0
    prc1_compact_h: float = 110.0
    basal_open_h: float = 0.02
    basal_compact_h: float = 0.02
    mat2a_site_h: float = 1.0
    ahcy_tetramer_h: float = 4.0
    adk_h: float = 15.0
    mtr_h: float = 12.0
    buffered_2og_mM: float = 0.050

    def __post_init__(self):
        if not all(math.isfinite(value) and value >= 0.0
                   for value in (getattr(self, field.name) for field in fields(self))):
            raise ValueError("Require finite nonnegative chromatin parameters")
        if self.genome_bp <= 0 or self.repeat_bp <= 0 or self.cohort_fraction > 1.0:
            raise ValueError("Require positive genome/spacing and a chromatin fraction in [0, 1]")
        if max(self.initial_open_fraction, self.boundary_access) > 1.0:
            raise ValueError("Require fractions in [0, 1]")


@dataclass(frozen=True)
class ChromatinFlux:
    dstate_h: np.ndarray
    methionine_fmol_h: float
    acetyl_coa_fmol_h: float
    coa_fmol_h: float
    atp_to_adp_fmol_h: float
    atp_sequestered_fmol_h: float
    amp_recovered_fmol_h: float
    ppi_released_fmol_h: float
    phosphate_released_fmol_h: float
    readouts: dict[str, float]


def _sat(concentration, half):
    return concentration / (concentration + half)


def _bound(reader, sites, kd_fmol):
    """Physical root of the binding balance for one reader per site."""
    total = reader + sites + kd_fmol
    discriminant = (reader - sites) ** 2 + kd_fmol * (2.0 * (reader + sites) + kd_fmol)
    return 2.0 * reader * sites / (total + math.sqrt(discriminant))


class Chromatin:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, cytosol_pl, parameters=Parameters(), *, size_scale=1.0):
        if not all(math.isfinite(value) and value > 0.0 for value in (cytosol_pl, size_scale)):
            raise ValueError("Require positive HeLa cytosolic volume and copy scale")
        self.p = parameters
        self.cytosol_pl = cytosol_pl
        self.fmol_per_u = cytosol_pl / 1000.0
        self.scaffold_fmol = (parameters.genome_bp / parameters.repeat_bp
                              * parameters.cohort_fraction / MOLECULES_PER_FMOL)
        self.bounds = {gene: copies * size_scale * parameters.boundary_access / MOLECULES_PER_FMOL
                       for gene, copies in BOUNDARY_COPIES.items()}
        # Effective footprint (one H3 tail per modeled position). These
        # fractions are operational access to chemistry in the two states.
        self.closed_open_access = np.array([0.35, 1.0])
        self.site_half_fmol = max(1e-20, self.scaffold_fmol * 0.15)

    def initial(self):
        # Illustrative local mark mix. HeLa methyl intermediates are resolved
        # experimentally (PMC3048685), but this selected cohort is unknown.
        marks = self.scaffold_fmol * np.array((0.35, 0.12, 0.12, 0.27, 0.14))
        access = self.p.initial_open_fraction
        donors = self.cytosol_pl * np.array((self.p.initial_sam_mM, self.p.initial_sah_mM,
                                           self.p.initial_ado_mM, self.p.initial_hcy_mM))
        return np.r_[marks * (1.0 - access), marks * access, donors, 0.0]

    @staticmethod
    def adenyl_equivalents(state):
        """Adenosyl compounds still in the cell plus dilution exchange."""
        return float(np.sum(state[SAM:ADO + 1]) + state[ADENYL_EXCHANGE])

    def _complexes(self, enzyme):
        # CPX-2320/2329 and the native shared partner model use one
        # common EED/SUZ12/RBBP/EPOP set. RBBP4 and RBBP7 are alternatives
        # (PMC7571800); use one different PCL partner per EZH variant.
        rbbp = enzyme["RBBP4"] + enzyme["RBBP7"]
        shared = min(enzyme["EED"], enzyme["SUZ12"], rbbp, enzyme["EPOP"])
        demand1 = min(enzyme["EZH1"], enzyme["MTF2"])
        demand2 = min(enzyme["EZH2"], enzyme["PHF19"])
        demand = demand1 + demand2
        assembled_fraction = 0.80 * min(1.0, shared / demand) if demand > 0 else 0.0
        prc2_1, prc2_2 = demand1 * assembled_fraction, demand2 * assembled_fraction
        rbbp -= prc2_1 + prc2_2

        # One HDAC per MTA and two histone-binding RBBPs per HDAC site
        # are effective NuRD constraints (CPX-922). Add the available
        # homologous subunits before applying the limiting stoichiometries.
        nurd = min(enzyme["HDAC1"] + enzyme["HDAC2"],
                   enzyme["MTA1"] + enzyme["MTA2"] + enzyme["MTA3"], 0.5 * rbbp,
                   2.0 * (enzyme["CHD3"] + enzyme["CHD4"]), 2.0 * enzyme["MBD3"],
                   2.0 * (enzyme["GATAD2A"] + enzyme["GATAD2B"]))
        gbaf = min(enzyme["SMARCA4"], enzyme["BRD9"], enzyme["BICRA"] + enzyme["BICRAL"])
        prc1 = min(enzyme["RNF2"], enzyme["BMI1"], enzyme["CBX2"], enzyme["PHC3"])
        return prc2_1, prc2_2, 0.50 * nurd, 0.50 * gbaf, 0.50 * prc1

    def flux(self, state, *, active_u, methionine_fmol, atp_mM, acetyl_coa_fmol,
             growth_h, oxygen_mM=0.20, mtr_factor=1.):
        p = self.p
        x = np.maximum(0.0, state)
        sites = x[:HISTONES].reshape((2, len(MARKS)))
        sites_total = sites.sum(axis=0)
        sam, sah, ado, hcy = x[SAM:HCY + 1] / self.cytosol_pl
        atp = max(0.0, atp_mM)
        enzyme = {gene: max(0.0, float(active_u[gene])) * self.fmol_per_u if gene in active_u
                  else self.bounds.get(gene, 0.0) for gene, _ in GENES}
        prc2_1, prc2_2, nurd, gbaf, prc1 = self._complexes(enzyme)

        # l08_ent1 (ADK), l10_mat2a (MAT2A) and l11_ahcy (AHCY).
        # MAT2A human purified Met 23 µM, ATP 98 µM (PMC8315116),
        # feedback scale 0.28 mM from PMC8638259. One catalytic site per
        # assembled MAT2A chain. AHCY active_u is delivered chain equivalents,
        # hence one tetramer per four chains. AHCY midpoint/drive are assumed.
        met = max(0.0, methionine_fmol) / self.cytosol_pl
        mat = (p.mat2a_site_h * enzyme["MAT2A"] * _sat(met, 0.023) * _sat(atp, 0.098)
               / (1.0 + sam / 0.28))
        hydrolysis = sah / 0.020
        condensation = (ado / 0.003) * (hcy / 0.010)
        ahcy = (p.ahcy_tetramer_h * enzyme["AHCY"] / 4.0
                * (hydrolysis - 2.0 * condensation) / (1.0 + hydrolysis + condensation))
        adk = p.adk_h * enzyme["ADK"] * _sat(ado, 0.003) * _sat(atp, 0.10)
        remethyl = p.mtr_h * enzyme["MTR"] * _sat(hcy, 0.010) * mtr_factor

        # BRD4 and YEATS4 share one effective acetyl-docking site per
        # marked H3. Both Kd values are a common assumed 1 µM in accessible
        # water. CDYL2 recognition of canonical H3K27me3 is supported by
        # PDB 6V3N (Dong et al., PMID 32470319); assume 20 µM effective Kd.
        acetyl_docks = sites[:, AC] * self.closed_open_access
        acetyl_dock_total = float(acetyl_docks.sum())
        ac_readers = enzyme["BRD4"] + enzyme["YEATS4"]
        ac_bound = _bound(ac_readers, acetyl_dock_total, 0.001 * self.cytosol_pl)
        brd_fraction = enzyme["BRD4"] / ac_readers if ac_readers > 0 else 0.0
        accessible_me3 = sites[:, ME3] * self.closed_open_access
        me3_dock_total = float(accessible_me3.sum())
        cdyl2 = _bound(enzyme["CDYL2"], me3_dock_total, 0.020 * self.cytosol_pl)
        # Bound readers occupy subsets of their effective dock pools.
        ac_access = 1.0 - (ac_bound / acetyl_dock_total if acetyl_dock_total > 0 else 0.0)
        me3_access = 1.0 - (cdyl2 / me3_dock_total if me3_dock_total > 0 else 0.0)

        # Writer chemistry retains the catalyst. The HAT pair uses the
        # same free K27 and acetyl-CoA (CBP PMC5502626, p300 PMC2952196).
        bare_access = self.closed_open_access * sites[:, BARE]
        acetyl_transfer = (p.acetyl_writer_h * (enzyme["CREBBP"] + enzyme["EP300"])
                           * _sat(max(0.0, acetyl_coa_fmol) / self.cytosol_pl, 0.005)
                           * bare_access / (self.site_half_fmol + bare_access.sum()))
        acetate_release = (p.nurd_site_h * nurd * ac_access * acetyl_docks
                           / (self.site_half_fmol + acetyl_dock_total))

        prc2_sites = sites[:, METHYL_FROM] * self.closed_open_access[:, None]
        terminal_feedback = float(sites_total[ME3]) / (self.site_half_fmol + sites_total[ME3])
        # Native prc2_transfers.py assigns stronger me3 feedback to EZH2
        # after PMC5949877 (mouse ESCs). Donor and SAH scales are assumed.
        writer_scale = (p.prc2_writer_h * _sat(sam, 0.010) / (1.0 + sah / 0.020)
                        / (self.site_half_fmol + prc2_sites.sum()))
        methyl1 = writer_scale * prc2_1 * prc2_sites * np.array([1.0, 1.0, 0.5])
        methyl2 = writer_scale * prc2_2 * prc2_sites * np.array([1.0, 1.0, 0.5 + terminal_feedback])
        methyl = methyl1 + methyl2

        # One KDM oxidation uses O2 and 2-oxoglutarate, releasing succinate,
        # CO2 and formaldehyde. KDM6A 180 µM O2 and KDM6B 20 µM O2 are
        # borrowed purified human catalytic-fragment scales (PMC7336390).
        eraser_sites = sites[:, METHYL_TO] * self.closed_open_access[:, None]
        eraser_sites[:, -1] *= me3_access
        oxygen = max(0.0, oxygen_mM)
        eraser_capacity = (p.kdm6a_h * enzyme["KDM6A"] * _sat(oxygen, 0.180)
                           + p.kdm6b_h * enzyme["KDM6B"] * _sat(oxygen, 0.020))
        oxidize = (eraser_capacity * _sat(p.buffered_2og_mM, 0.050) * eraser_sites
                   * np.array([0.1, 1.0, 1.0]) / (self.site_half_fmol + eraser_sites.sum()))

        # SC01 access topology, with one ATP per effective gBAF opening.
        # BRD4 is an optional recruitment aid. Compact with the available
        # live CBX2 PRC1 (CPX-7544) and methyl mark instead of an inferred
        # H2AK119ub flux. Physical PRC1 compaction is supported by PMID 15567868.
        brd4 = ac_bound * brd_fraction
        opening_signal = _sat(float(sites_total[AC]), self.site_half_fmol)
        aid = 1.0 + _sat(brd4, self.site_half_fmol * 0.05)
        remodeling = (p.gbaf_open_h * gbaf * _sat(atp, 0.10) * opening_signal * aid
                      * sites[CLOSED] / (self.site_half_fmol + sites[CLOSED].sum()))
        close_signal = 0.15 + 0.85 * terminal_feedback
        compaction = (p.prc1_compact_h * prc1 * close_signal * sites[OPEN]
                      / (self.site_half_fmol + sites[OPEN].sum()))
        net_opening = remodeling - compaction + p.basal_open_h * sites[CLOSED] - p.basal_compact_h * sites[OPEN]

        dsites = -(p.scaffold_turnover_h + growth_h) * sites
        dsites[CLOSED, BARE] += (p.scaffold_turnover_h + growth_h) * self.scaffold_fmol
        dsites[CLOSED] -= net_opening
        dsites[OPEN] += net_opening
        acetyl_net = acetyl_transfer - acetate_release
        dsites[:, BARE] -= acetyl_net
        dsites[:, AC] += acetyl_net
        net_methyl = methyl - oxidize
        dsites[:, METHYL_FROM] -= net_methyl
        dsites[:, METHYL_TO] += net_methyl

        acetyl_h = float(acetyl_transfer.sum())
        methyl_h = float(methyl.sum())
        demethyl_h = float(oxidize.sum())
        remodel_h = float(remodeling.sum())
        donor_derivatives = np.asarray((mat - methyl_h, methyl_h - ahcy, ahcy - adk,
                                        ahcy - remethyl)) - growth_h * x[SAM:HCY + 1]
        adenyl_exchange = growth_h * float(x[SAM:ADO + 1].sum())
        return ChromatinFlux(
            np.r_[dsites.ravel(), donor_derivatives, adenyl_exchange],
            remethyl - mat, -acetyl_h, acetyl_h, remodel_h + adk, mat, adk, mat, mat + remodel_h,
            {**{f"chromatin_h3k27_{mark}_fmol": float(amt) for mark, amt in zip(MARKS, sites_total, strict=True)},
             "chromatin_scaffold_fmol": float(sites_total.sum()),
             "chromatin_open_fraction": float(sites[OPEN].sum() / max(1e-20, sites_total.sum())),
             "chromatin_brd4_bound_fmol": brd4,
             "chromatin_yeats4_bound_fmol": ac_bound - brd4,
             "chromatin_cdyl2_bound_fmol": cdyl2,
             "chromatin_ezh1_prc2_fmol": prc2_1,
             "chromatin_ezh2_prc2_fmol": prc2_2,
             "chromatin_nurd_sites_fmol": nurd,
             "chromatin_gbaf_fmol": gbaf,
             "chromatin_prc1_fmol": prc1,
             "chromatin_ezh1_methyl_fmol_h": float(methyl1.sum()),
             "chromatin_ezh2_methyl_fmol_h": float(methyl2.sum()),
             "chromatin_demethyl_fmol_h": demethyl_h,
             "chromatin_acetyl_fmol_h": acetyl_h,
             "chromatin_acetate_released_fmol_h": float(acetate_release.sum()),
             "chromatin_oxygen_used_fmol_h": demethyl_h,
             "chromatin_2og_used_fmol_h": demethyl_h,
             "chromatin_succinate_released_fmol_h": demethyl_h,
             "chromatin_formaldehyde_released_fmol_h": demethyl_h,
             "chromatin_co2_released_fmol_h": demethyl_h,
             "chromatin_sam_fmol": float(x[SAM]),
             "chromatin_sah_fmol": float(x[SAH]),
             "chromatin_adenosine_fmol": float(x[ADO]),
             "chromatin_homocysteine_fmol": float(x[HCY]),
             "chromatin_adenyl_growth_exchange_fmol": float(x[ADENYL_EXCHANGE]),
             "chromatin_mtr_folate_methyl_used_fmol_h": remethyl,
             "chromatin_atp_equivalents_fmol_h": remodel_h + adk + 2.0 * mat})
