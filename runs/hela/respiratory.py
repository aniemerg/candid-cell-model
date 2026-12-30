"""Stoichiometric availability for the existing HeLa respiratory budget.

Live delivered nuclear chains bound complete particles and assembly services.
The existing mitochondrial expression cohort supplies the relative amount of
each mitochondrially encoded complement. No second electron or ATP flux is
introduced. Report physical amounts in HeLa U and apply only relative changes
to the previously calibrated O2 offer and ATP synthase availability.
"""

from dataclasses import dataclass
import math

import numpy as np

from .matrix_iron import MatrixIronContents, MatrixIronSites


# Canonical accession and a unique HeLa RNA stock. COXFA4 is the current
# transcript symbol of O00483, called NDUFA4 in the frozen protein table.
# ATP5F1A is supplied by the existing fuel/metabolism expression layout.
GENES = (
    ("NDUFA1", "O15239"), ("NDUFA2", "O43678"), ("NDUFA3", "O95167"), ("NDUFA5", "Q16718"),
    ("NDUFA6", "P56556"), ("NDUFA8", "P51970"), ("NDUFA9", "Q16795"), ("NDUFA10", "O95299"),
    ("NDUFA11", "Q86Y39"), ("NDUFA12", "Q9UI09"), ("NDUFA13", "Q9P0J0"), ("NDUFAB1", "O14561"),
    ("NDUFB1", "O75438"), ("NDUFB2", "O95178"), ("NDUFB3", "O43676"), ("NDUFB4", "O95168"),
    ("NDUFB5", "O43674"), ("NDUFB6", "O95139"), ("NDUFB7", "P17568"), ("NDUFB8", "O95169"),
    ("NDUFB9", "Q9Y6M9"), ("NDUFB10", "O96000"), ("NDUFB11", "Q9NX14"), ("NDUFC2", "O95298"),
    ("NDUFS1", "P28331"), ("NDUFS2", "O75306"), ("NDUFS3", "O75489"), ("NDUFS4", "O43181"),
    ("NDUFS5", "O43920"), ("NDUFS6", "O75380"), ("NDUFS7", "O75251"), ("NDUFS8", "O00217"),
    ("NDUFV1", "P49821"), ("NDUFV2", "P19404"), ("NDUFV3", "P56181"),
    ("NDUFAF1", "Q9Y375"), ("NDUFAF2", "Q8N183"), ("NDUFAF3", "Q9BU61"), ("NDUFAF4", "Q9P032"),
    ("NDUFAF5", "Q5TEU4"), ("NDUFAF6", "Q330K2"), ("NDUFAF7", "Q7L592"), ("NDUFAF8", "A1L188"),
    ("ACAD9", "Q9H845"), ("ECSIT", "Q9BQ95"), ("TMEM126B", "Q8IUX1"), ("TIMMDC1", "Q9NPL8"),
    ("FOXRED1", "Q96CU9"), ("NUBPL", "Q8TB37"),
    ("SDHA", "P31040"), ("SDHB", "P21912"), ("SDHC", "Q99643"), ("SDHD", "O14521"),
    ("SDHAF1", "A6NFY7"), ("SDHAF2", "Q9NX18"), ("SDHAF3", "Q9NRP4"), ("SDHAF4", "Q5VUM1"),
    ("CYC1", "P08574"), ("UQCRC1", "P31930"), ("UQCRC2", "P22695"), ("UQCRFS1", "P47985"),
    ("UQCRB", "P14927"), ("UQCRQ", "O14949"), ("UQCRH", "P07919"), ("UQCR10", "Q9UDW1"),
    ("UQCR11", "O14957"), ("UQCC1", "Q9NVA1"), ("UQCC2", "Q9BRT2"), ("UQCC3", "Q6UW78"),
    ("BCS1L", "Q9Y276"), ("TTC19", "Q6DKK2"), ("COX7A2L", "O14548"), ("CYCS", "P99999"),
    ("COX4I1", "P13073"), ("COX5A", "P20674"), ("COX5B", "P10606"), ("COX6B1", "P14854"),
    ("COX6C", "P09669"), ("COX7A2", "P14406"), ("COX7B", "P24311"), ("COX7C", "P15954"),
    ("COX8A", "P10176"), ("COXFA4", "O00483"),
    ("PET100", "P0DJ07"), ("PET117", "Q6UWS5"), ("SURF1", "Q15526"), ("COA3", "Q9Y2R0"),
    ("COA6", "Q5JTJ3"), ("COX10", "Q12887"), ("COX11", "Q9Y6N1"), ("COX14", "Q96I36"),
    ("COX15", "Q7KZN9"), ("COX16", "Q9P0S2"), ("COX17", "Q14061"), ("COX18", "Q8N8Q8"),
    ("COX19", "Q49B96"), ("COX20", "Q5RI15"), ("SCO1", "O75880"),
    ("ATP5F1B", "P06576"), ("ATP5F1C", "P36542"), ("ATP5F1D", "P30049"), ("ATP5F1E", "P56381"),
    ("ATP5PB", "P24539"), ("ATP5PD", "O75947"), ("ATP5PF", "P18859"), ("ATP5PO", "P48047"),
    ("ATP5ME", "P56385"), ("ATP5MF", "P56134"), ("ATP5MG", "O75964"), ("ATP5MJ", "P56378"),
    ("ATP5MK", "Q96IX5"), ("ATPAF1", "Q5TC12"), ("ATPAF2", "Q8N5M1"), ("TMEM70", "Q9BUB7"),
    ("TMEM242", "Q9NWH2"), ("DNAJC30", "Q96LL9"),
    ("NFS1", "Q9Y697"), ("LYRM4", "Q9HD34"), ("ISCU", "Q9H1K1"), ("FXN", "Q16595"),
    ("AASDHPPT", "Q9NRN7"), ("FDXR", "P22570"), ("HSCB", "Q8IWL3"), ("GLRX5", "Q86SX6"),
    ("ISCA1", "Q9BUE6"), ("ISCA2", "Q86U28"), ("IBA57", "Q5T440"), ("NFU1", "Q9UMS0"),
    ("BOLA3", "Q53S33"), ("FECH", "P22830"), ("HCCS", "P53701"),
    ("SLC25A28", "Q96A46"), ("SLC25A37", "Q9NYZ2"), ("COQ2", "Q96H96"), ("COQ4", "Q9Y3A0"),
    ("COQ6", "Q9Y2Z9"), ("COQ7", "Q99807"), ("COQ8A", "Q8NI60"), ("COQ8B", "Q96D53"),
    ("COQ9", "O75208"),
)

NAMES = ("I", "II", "III", "IV", "V")
# One mt-encoded chain per named site, except II, which is all nuclear.
# Amounts of each complement are inferred at the HeLa reference and share
# one scale from Program's mitochondrial-encoded chain cohort. Sparse and
# discrepant peptide estimates are unsuitable for independently setting
# these amounts, and this model cannot predict isoform-specific mt loss.
MT_SUBUNITS = (
    ("MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6"),
    (),
    ("MT-CYB",),
    ("MT-CO1", "MT-CO2", "MT-CO3"),
    ("MT-ATP6", "MT-ATP8"),
)


def _single(names):
    return tuple(((gene,), 1) for gene in names.split())


# PDB 5XTD, PMC4938201 and l03_nduf* + l10_complex_i. One of each
# subunit except NDUFAB1, two. NDUFAB1 also serves ISC; allocate it below.
# NDUFA7 is stabilizing in l10_complex_i. NDUFC1 lacks a unique HeLa
# transcript assignment. Both omit a live numeric limit in this port.
CI = _single("""
NDUFA1 NDUFA2 NDUFA3 NDUFA5 NDUFA6 NDUFA8 NDUFA9 NDUFA10 NDUFA11 NDUFA12 NDUFA13
NDUFB1 NDUFB2 NDUFB3 NDUFB4 NDUFB5 NDUFB6 NDUFB7 NDUFB8 NDUFB9 NDUFB10 NDUFB11 NDUFC2
NDUFS1 NDUFS2 NDUFS3 NDUFS4 NDUFS5 NDUFS6 NDUFS7 NDUFS8 NDUFV1 NDUFV2 NDUFV3
""")
# PMC10161127 and l03_sdhb. Four distinct subunits per active particle.
CII = _single("SDHA SDHB SDHC SDHD")
# R-HSA-9866171 and l10_respiration. Record monomer equivalents here,
# then convert to two monomers per dimer when associating with IV.
CIII = _single("CYC1 UQCRC1 UQCRC2 UQCRFS1 UQCRB UQCRQ UQCRH UQCR10 UQCR11")
# PMC6170408 and l10_complex_iv. COXFA4 belongs here. l03_cox4i2 and
# l03_cox6b2 describe alternate IV slots. Their HeLa protein amounts are
# unresolved, so the matched default has COX4I1 and COX6B1. A caller may
# supply alternative amounts in the mapping to account for these forms.
# COX6A1/A2 likewise remain a separate complement with unresolved HeLa
# expression identity. The primary VIIa slot here uses COX7A2. COX7A2L
# acts at the III2–IV interface, outside that slot.
CIV = _single("COX5A COX5B COX6C COX7A2 COX7B COX7C COX8A COXFA4") + (
    (("COX4I1", "COX4I2"), 1), (("COX6B1", "COX6B2"), 1),
)
# PMC8020751 and l03_atp5f1b/l03_atp5f1c/l03_atp5po/l03_atp5mc1.
# F1 is alpha3 beta3 gamma delta epsilon. The stalk/accessory subunits
# are single-copy in this complete monomer. Three ATP5MC precursors
# produce the same mature c polypeptide (UniProt P05496). The HeLa RNA
# group and peptide evidence do not assign their separate contributions.
CV = _single("""
ATP5F1C ATP5F1D ATP5F1E ATP5PB ATP5PD ATP5PF ATP5PO ATP5ME ATP5MF ATP5MG ATP5MJ ATP5MK
""") + ((("ATP5F1A",), 3), (("ATP5F1B",), 3))
ASSEMBLIES = (CI, CII, CIII, CIV, CV)

# These factors are reusable assembly throughput rather than structural
# subunits. Individual abundances limit their selected route relative to
# the measured HeLa reference. Resident particles buffer acute losses.
# Sources: l03_ndufaf* and PMC4938201 for I, l03_sdhaf1/l02_sdhaf4 and
# PMC10161127 for II, l03_uqcc*/l02_bcs1l for III, l10_complex_iv and
# l03_cox15/l02_coa6_sco1/etc. for IV, PMC8020751 for V. Assemble the
# matched MCIA quartet for Complex I. DNAJC30's V repair option follows
# l03b_dnajc30_atp5f1b, with a smaller resident-supported effect below.
HELPERS = (
    _single("""
    NDUFAF1 ACAD9 ECSIT TMEM126B TIMMDC1 NDUFAF2 NDUFAF3 NDUFAF4 NDUFAF5
    NDUFAF6 NDUFAF7 NDUFAF8 FOXRED1 NUBPL
    """),
    _single("SDHAF1 SDHAF2 SDHAF3 SDHAF4"),
    _single("UQCC1 UQCC2 UQCC3 BCS1L TTC19"),
    _single("PET100 PET117 SURF1 COA3 COA6 COX11 COX14 COX16 COX17 COX18 COX19 COX20 SCO1"),
    _single("ATPAF1 ATPAF2"),
)
COMP_ACCESS = ("COX4I2", "COX6B2", "COX6A1", "COX6A2", "ATP5MC1", "ATP5MC2", "ATP5MC3")
ISC_CORE = ("NFS1", "LYRM4", "ISCU", "FXN")
HEAVY_CLUSTER_TRANSFER = _single("ISCA1 ISCA2 IBA57 NFU1 BOLA3")
ISC_TRANSFER = _single("FDXR HSCB GLRX5")
MITO_IRON = ((("SLC25A28", "SLC25A37"), 1),)
Q_MACHINERY = _single("COQ2 COQ4 COQ6 COQ7 COQ9") + ((("COQ8A", "COQ8B"), 1),)
# Cluster sites per complex I/II/III monomer (PMC4938201, PMC10161127,
# and R-HSA-9866171). Heme sites per II, III, IV likewise count one heme
# b, two b plus a c1, and two a-type hemes. Use these numbers to share
# relative loading capacity, with no new Fe, O2 or ATP mass flux.
FE_SITES = np.array((8.0, 3.0, 1.0, 0.0, 0.0))
HEME_SITES = np.array((0.0, 1.0, 3.0, 2.0, 0.0))
# PMC4224586 and PMC7911444. Count elemental Fe in two [2Fe-2S] plus
# six [4Fe-4S] clusters in I, three clusters of 2, 3 and 4 Fe in II, and
# one [2Fe-2S] Rieske site per III monomer. Each heme has one Fe.
CLUSTER_FE = np.array((28.0, 9.0, 2.0, 0.0, 0.0))
FES_AGING_MARKERS = ("NDUFS1", "SDHB", "UQCRFS1")
HEME_AGING_MARKERS = ("SDHC", "CYC1", "COX5B", "CYCS")
DEFAULT_INTRINSIC_H = 0.018123002  # frozen HeLa turnover prior, usual class


def _capacity(u, requirement):
    alternatives, stoichiometry = requirement
    if len(alternatives) == 1:
        return u[alternatives[0]] / stoichiometry
    return sum(u.get(gene, 0.0) for gene in alternatives) / stoichiometry


def _bounds(u):
    return tuple(np.array([_capacity(u, slot) for slot in spec]) for spec in ASSEMBLIES)


def _grant(demand, capacity):
    return min(1.0, capacity / demand) if demand > 0.0 else 1.0


def _site_loss_h(site_counts, markers, intrinsic_loss_h):
    """Fe-weighted turnover proxy from existing chain retirement hazard."""
    total = float(sum(site_counts))
    if total <= 0.0:
        return DEFAULT_INTRINSIC_H
    loss = sum(count * intrinsic_loss_h.get(marker, DEFAULT_INTRINSIC_H)
               for count, marker in zip(site_counts, markers, strict=True))
    return loss / total


@dataclass(frozen=True)
class RespiratoryFlux:
    oxygen_scale: float
    synthase_scale: float
    readouts: dict[str, float]
    iron_sites: MatrixIronSites | None = None


@dataclass(frozen=True)
class Respiratory:
    enabled: bool = True
    # Working pools in the relevant form are unknown. Limit the inferred
    # accessible amount of surplus constituents to this fold over the
    # reference composition bottleneck. Within a run use the same fraction
    # of each constituent as expression changes. Set inf for whole totals.
    nuclear_headroom: float = 1.25
    # The mt peptide counts cannot separately constrain slot abundance.
    # Carry one matched complement at 1.25 times reference demand, using
    # the live mt cohort multiplier. Unresolved nuclear complements (for
    # example c8) start with the same spare fraction, buffered separately.
    encoded_headroom: float = 1.25
    accessory_headroom: float = 1.25
    # Reusable assembly support changes the eligible fraction. Preserve
    # 25% basal resident capacity through an acute helper activity block.
    # This proxy describes a short window, without modeling eventual decay
    # of the resident population or accumulation of unassembled complexes.
    resident_fraction: float = 0.25
    support_headroom: float = 1.15
    complex_ii_share: float = 0.20  # assumed fed Q entry share with only I and II resolved

    def __post_init__(self):
        if not self.nuclear_headroom >= 1.0 or not all(
            math.isfinite(value) and value >= 1.0
            for value in (self.encoded_headroom, self.accessory_headroom, self.support_headroom)
        ):
            raise ValueError("Respiratory capacity reserves must be at least onefold")
        if not 0.0 <= self.resident_fraction <= 1.0 or not 0.0 <= self.complex_ii_share <= 1.0:
            raise ValueError("Respiratory fractions must lie in [0, 1]")

    def program(self, reference_u):
        """Set availability relative to the same pre-intervention HeLa chains."""
        if not self.enabled:
            return RespiratoryProgram(self, {}, (), np.ones(len(NAMES)), np.ones(len(NAMES)))
        required = ("ATP5F1A", *(gene for gene, _ in GENES))
        reference = {gene: float(reference_u[gene]) for gene in required}
        reference.update((gene, float(reference_u[gene])) for gene in COMP_ACCESS if gene in reference_u)
        if not all(math.isfinite(amount) and amount >= 0.0 for amount in reference.values()) or not all(
            reference[gene] > 0.0 for gene in required
        ):
            raise ValueError("Respiratory reference requires positive delivered amounts for matched chains")
        slots = _bounds(reference)
        raw = np.array([caps.min() for caps in slots])
        eligible = tuple(np.minimum(1.0, self.nuclear_headroom * bound / caps) for bound, caps in zip(raw, slots, strict=True))
        tmp = RespiratoryProgram(self, reference, eligible, raw, raw)
        _, initial, _ = tmp._assemblies(
            reference, {}, mt_relative=1.0, matrix_iron_scale=1.0, matrix_iron=None, intrinsic_loss_h={},
        )
        if np.any(initial <= 0.0):
            raise ValueError("Respiratory normalization requires an active reference for every complex")
        return RespiratoryProgram(self, reference, eligible, raw, initial)


@dataclass(frozen=True)
class RespiratoryProgram:
    config: Respiratory
    reference_u: dict[str, float]
    eligible: tuple[np.ndarray, ...]
    reference_structural_u: np.ndarray
    reference_active_u: np.ndarray

    def _assemblies(self, u, activity, *, mt_relative, matrix_iron_scale, matrix_iron, intrinsic_loss_h):
        cfg, reference = self.config, self.reference_u
        bounds = _bounds(u)
        structural = np.array([(slot * eligible).min() for slot, eligible in zip(bounds, self.eligible, strict=True)])
        structural_unlimited = np.array([slot.min() for slot in bounds])
        # Mt complements are distinct species and are committed once per
        # particle. All are scaled by one external, existing expression
        # cohort. The c8 and VIa slots remain independently replaceable.
        encoded = self.reference_structural_u * cfg.encoded_headroom * max(0.0, mt_relative)
        structural = np.minimum(structural, np.where([bool(genes) for genes in MT_SUBUNITS], encoded, np.inf))
        v_c = (sum(u[g] for g in ("ATP5MC1", "ATP5MC2", "ATP5MC3") if g in u) / 8.0
               if any(g in u for g in ("ATP5MC1", "ATP5MC2", "ATP5MC3"))
               else cfg.accessory_headroom * self.reference_structural_u[4])
        iv_a = (sum(u[g] for g in ("COX6A1", "COX6A2") if g in u)
                if "COX6A1" in u or "COX6A2" in u
                else cfg.accessory_headroom * self.reference_structural_u[3])
        structural[3] = min(structural[3], iv_a)
        structural[4] = min(structural[4], v_c)

        usable = u if not activity else {
            gene: amount * max(0.0, activity.get(gene, 1.0)) for gene, amount in u.items()
        }

        def support(requirements, *, spare=cfg.support_headroom, ceiling=1.0):
            raw = min(_capacity(usable, r) / _capacity(reference, r) for r in requirements)
            return cfg.resident_fraction + (1.0 - cfg.resident_fraction) * min(ceiling, spare * raw)

        # PMC6525205 and l01_niaufx/l03_nfs1_acp. Use two of each NFS1,
        # LYRM4, ISCU, FXN and ACP in the resident dimeric form. Allocate
        # the same phosphopantetheinylated ACP across I and ISC. AASDHPPT
        # (l06_aasdhppt) controls the effective holo fraction of ACP.
        isc = min(usable[gene] for gene in ISC_CORE) / 2.0
        acp = usable["NDUFAB1"] * support(_single("AASDHPPT"))
        acp_fraction = _grant(2.0 * (structural[0] + isc), acp)
        structural[0] *= acp_fraction
        isc *= acp_fraction
        ref_isc = min(reference[gene] for gene in ISC_CORE) / 2.0
        ref_isc *= _grant(2.0 * (self.reference_structural_u[0] + ref_isc), reference["NDUFAB1"])
        isc_scale = cfg.resident_fraction + (1.0 - cfg.resident_fraction) * min(
            1.0, cfg.support_headroom * isc / ref_isc,
        )
        # The linked mode charges mitoferrin availability only when the
        # cytosol transfers elemental Fe to matrix labile iron. Standalone
        # mode has an effective supply boundary in place of those stocks.
        iron = min(1.0, max(0.0, matrix_iron_scale))
        if matrix_iron is None:
            iron *= support(MITO_IRON)
        fes_support = min(isc_scale, support(ISC_TRANSFER), iron)
        late_fe = support(HEAVY_CLUSTER_TRANSFER)
        heme_scale = min(iron, support(_single("FECH")))
        heme_a_support = support(_single("COX10 COX15"))
        heme_c_support = support(_single("HCCS"))
        cluster_loads = CLUSTER_FE[:3] * structural[:3]
        heme_loads = HEME_SITES[1:4] * structural[1:4]
        fe_s_capacity = float(cluster_loads.sum())
        heme_capacity = float(heme_loads.sum()) + u["CYCS"]
        # One cytochrome c1 heme per III monomer plus one CYCS heme need
        # HCCS. COX10/15 affect the two heme-a sites of IV. Share Fe in
        # proportion to these lumped site populations before binding.
        heme_ligation = 1.0
        if heme_capacity > 0.0:
            heme_ligation -= (1.0 - heme_c_support) * (structural[2] + u["CYCS"]) / heme_capacity
            heme_ligation -= (1.0 - heme_a_support) * heme_loads[2] / heme_capacity
        iron_sites = MatrixIronSites(
            fe_s_capacity_u=fe_s_capacity,
            heme_capacity_u=heme_capacity,
            fe_s_turnover_h=_site_loss_h(cluster_loads, FES_AGING_MARKERS, intrinsic_loss_h),
            heme_turnover_h=_site_loss_h((*heme_loads, u["CYCS"]), HEME_AGING_MARKERS, intrinsic_loss_h),
            fe_s_loading_scale=min(fes_support, late_fe),
            heme_loading_scale=heme_scale * heme_ligation,
            mitoferrin_u=sum(usable[gene] for gene in MITO_IRON[0][0]),
        )
        if matrix_iron is None:
            fe_grant = _grant(float(FE_SITES @ structural), float(FE_SITES @ self.reference_structural_u)
                              * cfg.support_headroom * fes_support)
            heme_grant = _grant(float(HEME_SITES @ structural), float(HEME_SITES @ self.reference_structural_u)
                                * cfg.support_headroom * heme_scale)
            heme_c = _grant(structural[2] + u["CYCS"], (self.reference_structural_u[2] + reference["CYCS"])
                            * cfg.support_headroom * min(heme_scale, heme_c_support))
            loaded = (min(fe_grant, late_fe), min(fe_grant, late_fe, heme_grant),
                      min(fe_grant, heme_grant, heme_c), min(heme_grant, heme_a_support))
        else:
            fe_grant = _grant(fe_s_capacity, max(0.0, matrix_iron.fe_s_bound_u))
            heme_grant = _grant(heme_capacity, max(0.0, matrix_iron.heme_bound_u))
            heme_c = heme_grant
            loaded = (fe_grant, min(fe_grant, heme_grant), min(fe_grant, heme_grant), heme_grant)
        cytochrome = u["CYCS"] * heme_c * max(0.0, activity.get("CYCS", 1.0))

        # The unbound/occupied structure count is separate from specific
        # capacity. An intervention on a subunit gates its modeled role
        # without making its chains available for a second particle.
        # When a structural slot is zero, the particle count already
        # vanishes. Only inhibition needs a second pass over these slots.
        direct = 1.0 if not activity else np.array([
            np.divide(available, total, out=np.zeros_like(total), where=total > 0.).min()
            for available, total in zip(_bounds(usable), bounds, strict=True)
        ])
        helpers = np.array([support(requirements) for requirements in HELPERS])
        # PMC8020751 human cell data connect TMEM70 and TMEM242 to both
        # V rotor assembly and I assembly factors. Assume a shared offer
        # scaled to the sum of the two reference assembly demands and
        # use one relative service unit per participating particle.
        scaffold = support(_single("TMEM70 TMEM242"))
        scaffold_capacity = cfg.support_headroom * scaffold * (
            self.reference_structural_u[0] + self.reference_structural_u[4]
        )
        scaffold_grant = _grant(structural[0] + structural[4], scaffold_capacity)
        helpers[0] = min(helpers[0], scaffold_grant)
        helpers[4] = min(helpers[4], scaffold_grant)
        beta_repair = 0.75 + 0.25 * support(_single("DNAJC30"))
        cofactor = np.array((*loaded, beta_repair))
        functional = structural * helpers * direct * cofactor
        # l03_cox7a2l. One III dimer + one IV monomer per bridged form.
        # Report carried particles once. Keep equal intrinsic III/IV
        # per-unit capacity across free and bound forms as in the donor.
        bridge = min(structural[2] / 2.0, structural[3], usable["COX7A2L"])
        iv_alt = _grant(u["COX4I1"] + u.get("COX4I2", 0.0), u.get("COX4I2", 0.0))
        readouts = {
            "resp_isc_dimer_u": isc,
            "resp_acp_on_complex_i_u": 2.0 * structural[0],
            "resp_acp_on_isc_u": 2.0 * isc,
            "resp_acp_free_u": max(0.0, acp - 2.0 * (structural[0] + isc)),
            "resp_iron_loading_scale": iron,
            "resp_fe_s_fraction": fe_grant,
            "resp_heme_fraction": heme_grant,
            "resp_fe_s_iron_capacity_u": fe_s_capacity,
            "resp_heme_iron_capacity_u": heme_capacity,
            "resp_cytochrome_c_u": cytochrome,
            "resp_cytochrome_scale": cytochrome / reference["CYCS"],
            "resp_coq_scale": support(Q_MACHINERY, spare=1.0, ceiling=math.inf),
            "resp_i_v_assembly_grant": scaffold_grant,
            "resp_complex_iii_dimer_iv_u": bridge,
            "resp_complex_iii_free_u": structural[2] - 2.0 * bridge,
            "resp_complex_iv_free_u": structural[3] - bridge,
            "resp_complex_iv_cox4i2_u": structural[3] * iv_alt,
            "resp_unresolved_c8_rotor_u": v_c,
        }
        for name, amount, raw_cap, mt_cap, active, genes in zip(
            NAMES, structural, structural_unlimited, encoded, functional, MT_SUBUNITS, strict=True,
        ):
            readouts[f"resp_{name.lower()}_assembled_u"] = amount
            readouts[f"resp_{name.lower()}_structural_bound_u"] = raw_cap
            readouts[f"resp_{name.lower()}_active_u"] = active
            if genes:
                readouts[f"resp_{name.lower()}_mt_complement_u"] = mt_cap
        return readouts, functional, iron_sites

    def flux(
        self, delivered_u, *, mt_relative, activity=None, matrix_iron_scale=1.0,
        matrix_iron: MatrixIronContents | None = None, intrinsic_loss_h=None,
    ):
        """Scale existing O2 and ATP synthase with live respiratory chains.

        Intrinsic loss input maps gene to first-order h⁻¹ before dilution.
        A linked matrix-iron state gates active cofactor occupancy. The
        returned vacancy targets and turnover feed the one iron balance.
        """
        if not self.config.enabled:
            return RespiratoryFlux(1.0, 1.0, {})
        live = {gene: max(0.0, delivered_u[gene]) for gene in self.reference_u if gene not in COMP_ACCESS}
        live.update((gene, max(0.0, delivered_u[gene])) for gene in COMP_ACCESS if gene in delivered_u)
        readouts, active, iron_sites = self._assemblies(
            live, activity or {}, mt_relative=mt_relative, matrix_iron_scale=matrix_iron_scale,
            matrix_iron=matrix_iron, intrinsic_loss_h=intrinsic_loss_h or {},
        )
        scales = active / self.reference_active_u
        ci, cii, ciii, civ, synthase = scales
        # I and II supply the shared Q pair. III and IV then share the
        # terminal flux with mobile cyt c, as in l10_respiration. Retain
        # the fitted HeLa O2 and ATP/O2 conversion instead of inferring a
        # physical turnover number from synthetic SC03 units or MS totals.
        f = self.config.complex_ii_share
        oxygen = min((1.0 - f) * ci + f * cii, ciii, civ, readouts["resp_coq_scale"], readouts["resp_cytochrome_scale"])
        readouts.update((f"resp_{name.lower()}_scale", value) for name, value in zip(NAMES, scales, strict=True))
        readouts.update(resp_oxygen_scale=oxygen, resp_synthase_scale=synthase)
        return RespiratoryFlux(float(oxygen), float(synthase), readouts, iron_sites)
