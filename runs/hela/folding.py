"""Shared machinery for existing HeLa chain-delivery reactions.

Each client requests a passage rate in U/h. The caller owns its immature
and delivered amounts and applies the granted rate to both balances. The
machinery capacity uses live expressed chains and is reusable after each
passage. Rates are per hour, and 1 U = cytosol_pl amol per viable cell.
"""

from collections.abc import Mapping
from dataclasses import dataclass
import math

import numpy as np


# Exact canonical accession and gene pairs present in the HeLa frozen
# protein-maintenance and transcript-stock tables.
GENES = (
    ("HSPA8", "P11142"), ("DNAJB1", "P25685"),
    ("HSP90AA1", "P07900"), ("HSP90AB1", "P08238"), ("STIP1", "P31948"),
    ("CDC37", "Q16543"), ("PTGES3", "Q15185"),
    ("TCP1", "P17987"), ("CCT2", "P78371"), ("CCT3", "P49368"), ("CCT4", "P50991"),
    ("CCT5", "P48643"), ("CCT6A", "P40227"), ("CCT7", "Q99832"), ("CCT8", "P50990"),
    ("PFDN1", "O60925"), ("PFDN2", "Q9UHV9"), ("VBP1", "P61758"), ("PFDN4", "Q9NQP4"),
    ("PFDN5", "Q99471"), ("PFDN6", "O15212"),
    ("SRP54", "P61011"), ("SRPRA", "P08240"), ("SRPRB", "Q9Y5M8"),
    ("SEC61A1", "P61619"), ("SEC61B", "P60468"), ("SEC61G", "P60059"),
    ("HSPA5", "P11021"), ("DNAJB11", "Q9UBS4"), ("SIL1", "Q9H173"), ("HYOU1", "Q9Y4L1"),
    ("STT3A", "P46977"), ("STT3B", "Q8TCJ2"), ("OSTC", "Q9NRP0"),
    ("RPN1", "P04843"), ("RPN2", "P04844"), ("DDOST", "P39656"), ("DAD1", "P61803"),
    ("CANX", "P27824"), ("CALR", "P27797"), ("PDIA3", "P30101"),
    ("GET3", "O43681"), ("GET1", "O00258"), ("CAMLG", "P49069"),
    ("SGTA", "O43765"), ("BAG6", "P46379"),
    ("EMC1", "Q8N766"), ("EMC2", "Q15006"), ("EMC3", "Q9P0I2"),
    ("EMC4", "Q5J8M3"), ("EMC6", "Q9BV81"), ("EMC7", "Q9NPA0"),
    ("EMC8", "O43402"), ("EMC9", "Q9Y3B6"),
    ("TOMM20", "Q15388"), ("TOMM22", "Q9NS69"), ("TOMM40", "O96008"), ("TOMM70", "O94826"),
    ("TIMM17A", "Q99595"), ("TIMM17B", "O60830"), ("TIMM50", "Q3ZCQ8"),
    ("TIMM44", "O43615"), ("DNAJC19", "Q96DA6"), ("PAM16", "Q9Y3D7"),
    ("HSPA9", "P38646"), ("GRPEL1", "Q9HAV7"), ("GRPEL2", "Q8TAA5"),
    ("PMPCA", "Q10713"), ("PMPCB", "O75439"), ("HSPD1", "P10809"), ("HSPE1", "P61604"),
    ("TIMM9", "Q9Y5J7"), ("TIMM10", "P62072"), ("TIMM10B", "Q9Y5J6"),
    ("TIMM22", "Q9Y584"), ("TIMM29", "Q9BSF4"), ("AGK", "Q53H12"),
)

# Exact gene + accession join of Boundless bl_ost_* (Cherepanova et al.,
# PMID 31296534, HEK293 glycoproteins) with the HeLa maintenance table and
# unique transcript stocks. Source supplies the site and compartment. The
# HeLa join supplies only presence, without a measured folding requirement.
OST_CLIENTS = frozenset("""
ABCA7 ABI3BP ADGRA3 ADGRG2 APLP2 APMAP ASPH ATRN BAMBI BSCL2 C1GALT1C1 CALU CDCP1 CDH6 CELSR2
CEMIP2 CERS5 CERS6 CHST12 CLDN12 CLDND1 CNNM2 CPD CPQ CREG1 CRELD1 CRELD2 DCBLD1 DCBLD2 DCHS1
DGCR2 DNAJC10 DNASE1L1 DNASE2 DPP7 DPY19L4 ECEL1 EFNB1 ELFN2 EMP3 ENTPD4 EPHA5 EPHA7 EPHB4
ERFE ERGIC1 ERGIC2 ERGIC3 ERMP1 ERO1A ESAM FAM171A2 FAM174A FAM234A FAM234B FAT1 FAT2 FAT4
FKBP9 FLRT3 FOXRED2 FRAS1 FREM2 FRRS1 FSTL1 FUCA2 GDE1 GGT7 GINM1 GLG1 GLMP GLT8D1 GLT8D2
GOLIM4 GOLM1 GPR107 GPR180 GUCY2C HM13 HSPA13 ICAM5 IGF2R ITIH1 ITIH2 ITM2B ITPRIP KIAA1549
LMAN2 LMF2 LRFN1 LRP11 LRP1B LRRC8B LRRC8E LTBP3 MAL2 MCAM MCOLN1 MEGF9 MFAP3 MFGE8 MOXD1
MPZL2 MRC2 MYORG NCEH1 NCSTN NDST1 NDST2 NHLRC3 NUP210 NXPH4 OGFOD3 P2RX4 P4HTM PACC1 PCDH1
PCDH17 PCDH7 PDIA2 PGAP4 PLA2G15 PLBD2 PLPP1 PLXDC2 PODXL PON2 PPT2 PRADC1 PRCP PROM1 PRSS23
PTGFRN PTK7 PZP QSOX2 RCN1 RELN RHBDF1 RNF13 ROR1 SCARA3 SCPEP1 SEL1L3 SEMA4B SERINC1
SERPINI1 SIDT2 SLC12A6 SLC39A10 SLC39A14 SLCO3A1 SLCO4A1 SMPDL3A SORT1 SPINT1 SPINT2 STEAP4
SUCO SUSD5 SYPL1 TCTN2 TCTN3 TENM3 TM9SF1 TM9SF3 TMED4 TMED9 TMEM106C TMEM131 TMEM132A
TMEM161B TMEM179B TMEM231 TMEM245 TMEM248 TMEM62 TMEM9 TMX3 TOR3A TSPAN1 TSPAN13 TSPAN3
TSPAN31 TSPAN6 TSPAN9 TTYH3 TXNDC16 YIPF3 CDH1
""".split())
# CDH1 uses the distinct l06_cdh1_spc SEC61/OST route. The other selected
# transferases have lumen-facing catalytic domains; assign their unresolved
# delivery to the ER queue with the existing l06_srpsec61 approximation.
ER_CLIENTS = frozenset("""
B4GALT1 B4GALT2 B4GALT3 B4GALT4 B4GALT5 B4GALT7 B3GALT6 C1GALT1 B3GNT2
GALNT1 ENTPD6 CANT1 HSPA5 HYOU1 SIL1 DNAJB11 CALR CANX PDIA3 RPN1 RPN2 DDOST
STT3A STT3B DAD1 OSTC SEC61A1 SEC61G SLC2A1 SLC35A2 SLC35A3
""".split())
# Boundless matrix presequence selection (runs/expression_sources.py) plus
# explicit matrix_delivery callers and the shared HeLa redox/fuel enzymes.
# Timing, membrane potential and MPP access are effective here.
MATRIX_CLIENTS = frozenset("""
AARS2 ACAA2 ACADSB ACSF2 ACSF3 ACSM1 ACSM3 ACSM4 ACSM6 ACSS3 ALDH1B1 ALDH6A1
AMT ARG2 AUH CARS2 CLYBL CSKMT DGUOK ECI1 FAHD2A FAHD2B FASTKD1 FASTKD3 GFM1
HIBADH HIBCH HINT2 HTD2 IARS2 LARS2 LIPT1 LIPT2 MCAT MRM1 MRM3 MTFMT MTIF3
MTRF1 NADK2 NAGS OSGEPL1 PARS2 PCK2 PPA2 PPM1K PPTC7 PRORP SARDH SDHAF4 TK2
VARS2 WARS2 DECR1 ECHS1 GLDC HARS2 IVD NARS2 TRMT10C YARS2 TFAM COX5A COX5B
FDXR IDH2 DARS2 FDX2 MALSU1 ISCU MTRES1 ETFA MRPL14 MRPL45 MRPL12 MRPL32
NDUFA6 NDUFB9 GLRX5 SLIRP CS TEFM UQCRC1 UQCRC2 PC PCCA PCCB ATP5PO ATP5F1A
ATP5F1B ALDH18A1 MDH2 GOT2 GLS GLUD1 HSPA9 HSPD1 HSPE1 PMPCA PMPCB GRPEL1 GRPEL2
""".split())
# l03_timm9/l03_tomm70 and l03_timm22. Restrict to SLC25 carriers with
# multi-pass internal signals. Exclude the distinct SLC25A46 outer pathway.
CARRIER_CLIENTS = frozenset("""
SLC25A1 SLC25A3 SLC25A4 SLC25A5 SLC25A6 SLC25A10 SLC25A11 SLC25A12 SLC25A13
SLC25A16 SLC25A19 SLC25A20 SLC25A22 SLC25A24 SLC25A25 SLC25A32 TIMM23
""".split())
# Cytosolic donors l02_folding/l02_competition/l02_gnb5, l02_esr*
# and l12_dnajc7. Generic HSPA8 clients below come from existing explicit
# `folding` delivery routes with unresolved chaperone identity. Assigning
# them to this common pool is a replaceable physiological assumption.
HSPA8_CLIENTS = frozenset("""
CA3 FTCD PNP RBKS TUBGCP3 SPTY2D1 GANC DUS4L ENGASE DCP2 ENDOV CNOT9 PRMT9 PSTK
EIF4A1 SMG6 TSR3 PAN3 TYW1 TYW5 TARS1 DPH5 TRMT13 NDOR1 EEF1AKMT1 EEF1AKMT4
NAA40 NMT1 MTRR PWP1 ALKBH6 CARNMT1 GPD1L ANKZF1 DCUN1D5 USP34 FBXO7 MOB2
VCPIP1 AP2A2 CYTH2 ZFYVE26 UGDH ALDH9A1 JMJD4 AGBL1 AGBL2 AGBL3 AGBL5 NTPCR
ASS1 NAE1 DENND1C GDA UBE2G1 PITPNC1 RNF126 GAK RIN3 PPCDC FBXW11 WDR45B
ITPKB SETD3 GALE GMPS STIP1
""".split())


@dataclass(frozen=True)
class Machinery:
    name: str
    # A group sums alternatives, while all groups are required. Amounts
    # are site-equivalents derived from live chains at assumed assembly.
    groups: tuple[tuple[str, ...], ...]
    divisor: float = 1.0
    cycles_h: float = 6.0  # 1/T at the illustrative SC03 10-min clock
    cyt_atp: float = 0.0  # ATP molecules per granted productive cycle
    matrix_atp: float = 0.0
    length_weighted: bool = False

    def sites(self, active_u):
        return min(sum(max(0.0, active_u[gene]) for gene in group) for group in self.groups) / self.divisor


MACHINERY = (
    # l10_refolding, l02_dnajb1/l07_dnajb1. One productive HSPA8 ATP
    # cycle. J protein access is limited by an effective shared cohort.
    Machinery("hspa8", (("HSPA8",), ("DNAJB1",)), cyt_atp=1.0),
    # l02_esr1_chaperone and its CDC37 comparison. Separate transient
    # cochaperone opportunities from the common HSP90 dimer; assume one
    # effective ATP expenditure per productive release.
    Machinery("hsp90", (("HSP90AA1", "HSP90AB1"),), divisor=2.0, cyt_atp=1.0),
    Machinery("hop", (("STIP1",),)),
    Machinery("cdc37", (("CDC37",),)),
    Machinery("p23", (("PTGES3",),)),
    # l02_folding and l01_cct5, eight distinct subunits per ring. Treat a
    # ring as one reusable client site. Assume four ATP per effective ring
    # cycle from the four high-affinity subunits in PMID 23041314.
    # Use one of each of the six prefoldin chains (l02_pfdn2).
    Machinery("cct", (("TCP1",), ("CCT2",), ("CCT3",), ("CCT4",), ("CCT5",),
                       ("CCT6A",), ("CCT7",), ("CCT8",)), cyt_atp=4.0),
    Machinery("prefoldin", (("PFDN1",), ("PFDN2",), ("VBP1",), ("PFDN4",), ("PFDN5",), ("PFDN6",))),
    # l06_srpsec61 and l06_sec61a1/61b/61g. SRP54 and SRP receptor
    # constrain handoff. The shared cell charges two GTP on each granted
    # handoff. SEC61 pore occupation depends on length.
    Machinery("srp", (("SRP54",), ("SRPRA",), ("SRPRB",))),
    Machinery("sec61", (("SEC61A1",), ("SEC61B",), ("SEC61G",)), length_weighted=True),
    # l02_dnajb11/l02_sil1. One effective ATP per luminal BiP cycle;
    # SIL1 and HYOU1 give alternative exchange opportunities.
    Machinery("bip", (("HSPA5",), ("DNAJB11",), ("SIL1", "HYOU1")), cyt_atp=1.0),
    # l06_osta/l02_ost4_stt3b. STT3A/B share the common accessory set.
    # Treat available STT3A and STT3B as effective alternate productive
    # windows. OSTC, membrane proximity and donor access modify the route.
    Machinery("ost", (("STT3A", "STT3B"), ("RPN1",), ("RPN2",), ("DDOST",), ("DAD1",))),
    # l06_get3/l11_bag6, dimeric GET3 and 2 WRB (GET1):2 CAML receptor.
    # Effective one ATP per client release. One SGTA and BAG6 per
    # transfer site is an assumption. UBL4A and GET4 remain implicit.
    Machinery("get", (("GET3",), ("GET1",), ("CAMLG",)), divisor=2.0, cyt_atp=1.0),
    Machinery("tail_chaperone", (("SGTA",), ("BAG6",))),
    # l02_emc/l06_emc_assembly. Assume permissive membrane environment,
    # EMC8 or EMC9 service, and passive insertion of the selected client.
    Machinery("emc", (("EMC1",), ("EMC2",), ("EMC3",), ("EMC4",), ("EMC6",), ("EMC7",), ("EMC8", "EMC9"))),
    # l03_tom_transit and l03_tomm70. The receptor arms share TOMM40/22.
    Machinery("tom", (("TOMM40",), ("TOMM22",)), length_weighted=True),
    Machinery("tom20", (("TOMM20",),)),
    Machinery("tom70", (("TOMM70",),)),
    # l03_timm23_import, l03_timm17b and l03_p5cs. The HeLa transcript
    # estimate groups TIMM23 and TIMM23B. Available pore subunit is a
    # permissive boundary on the live TIMM17/TIMM50 proxy in this port.
    Machinery("tim23", (("TIMM17A", "TIMM17B"), ("TIMM50",)), length_weighted=True),
    # l03_tfam_import, l03_grpel_pair. Retain one matrix ATP per PAM
    # passage as the original lower bound. GRPEL1 is the exchange proxy;
    # additional GRPEL2 association is a bounded augmentation below.
    Machinery("pam", (("HSPA9",), ("TIMM44",), ("DNAJC19",), ("PAM16",), ("GRPEL1",)), matrix_atp=1.0),
    Machinery("mpp", (("PMPCA",), ("PMPCB",))),
    # l02_hspe1, PMID 32317635, one HSPD1 ring and one HSPE1 cap.
    # Assume one full seven-ATP ring cycle for OTC after entry.
    Machinery("hsp60", (("HSPD1",), ("HSPE1",)), divisor=7.0, matrix_atp=7.0),
    # l03_timm9 and l03_timm22, three of each small TIM in the soluble
    # complex and one of each modeled groove subunit. Matrix ATP is not
    # charged to this carrier-insertion route. Potential is a boundary.
    Machinery("small_tim", (("TIMM9",), ("TIMM10",)), divisor=3.0),
    Machinery("tim22", (("TIMM22",), ("TIMM29",), ("AGK",), ("TIMM10B",)), length_weighted=True),
)

# First matching route wins. Each group lists services that one productive
# passage requests together. Boundless's ligand, trimming, carrier subtype,
# quality selection, and proteolytic step alternatives remain in their runs.
CLIENT_GROUPS = (
    ("er", {"SEC61B", "VAMP2", "STX4"}, ("get", "tail_chaperone")),
    # PMID 30578317, SQS/FDFT1 tail anchor uses EMC without obligate GET3.
    ("er", {"FDFT1"}, ("emc",)),
    ("er", OST_CLIENTS, ("srp", "sec61", "ost", "bip")),
    ("er", ER_CLIENTS, ("srp", "sec61", "bip")),
    ("matrix", {"OTC"}, ("tom", "tom20", "tim23", "pam", "mpp", "hsp60")),
    ("matrix", MATRIX_CLIENTS, ("tom", "tom20", "tim23", "pam", "mpp")),
    ("inner_membrane", CARRIER_CLIENTS, ("hspa8", "tom", "tom70", "small_tim", "tim22")),
    ("folding", {"ACTB", "ACTG1", "TUBA1A", "TUBA1B", "TUBA1C", "TUBB", "TUBB2A", "TUBB2B",
                 "TUBA4A", "TUBA8", "TUBB3", "TUBB4A", "TUBB4B", "TUBB6"}, ("prefoldin", "cct")),
    ("folding", {"GNB1", "GNB2", "GNB4", "GNB5", "CDC20", "FZR1"}, ("cct",)),
    ("folding", {"CDK4", "CDK6", "AKT1"}, ("hspa8", "hsp90", "cdc37")),
    ("folding", {"ESR1", "ESR2", "NR3C1"}, ("hspa8", "hsp90", "hop", "p23")),
    ("folding", {"NOS3"}, ("hspa8", "hsp90")),
    ("folding", HSPA8_CLIENTS, ("hspa8",)),
)
CLIENT = {
    gene: (route, services)
    for route, members, services in reversed(CLIENT_GROUPS)
    for gene in members
}


def client_routes(genes):
    """Return delivery compartments for recognized, already selected genes."""
    return {gene: CLIENT[gene][0] for gene in genes if gene in CLIENT}


def machinery_genes(genes):
    """Include machinery needed to deliver any machinery being promoted."""
    selected = set(genes)
    while True:
        used = {service for gene in selected if gene in CLIENT for service in CLIENT[gene][1]}
        names = {gene for m in MACHINERY if m.name in used for group in m.groups for gene in group}
        if "ost" in used:
            names.add("OSTC")
        if "pam" in used:
            names.add("GRPEL2")
        if names <= selected:
            break
        selected.update(names)
    return tuple(pair for pair in GENES if pair[0] in names)


def _resources(services, active_u):
    from .endocytosis import UNCOATING_SHARE
    amounts = []
    for m in services:
        sites = m.sites(active_u)
        if m.name == "hspa8":
            sites = min(sites, max(0., active_u["HSPA8"]) * (1. - UNCOATING_SHARE))
        if m.name == "ost":
            # DC2/OSTC supports the translocon-coupled A arm. B can
            # rescue a missed window with its own sites (PMC2859625).
            sites = min(sites, min(active_u["STT3A"], active_u["OSTC"]) + active_u["STT3B"])
        amounts.append(max(0.0, sites))
    return np.asarray(amounts)


def _service_rate_factors(services, active_u):
    # l03_grpel_pair: GRPEL2 speeds recycling on existing motor sites
    # through GRPEL1 association. Assume up to twofold, with same-scale
    # half occupancy and no extra motor sites (PMIDs 28848044/30098457).
    return np.asarray([
        1.0 + max(0.0, active_u["GRPEL2"]) / (1.0 + max(0.0, active_u["GRPEL2"]))
        if m.name == "pam" else 1.0
        for m in services
    ])


@dataclass(frozen=True)
class FoldingFlux:
    multiplier: np.ndarray
    delivered_u_h: np.ndarray
    cyt_atp_to_adp_fmol_h: float
    matrix_atp_to_adp_fmol_h: float
    readouts: dict[str, float]


@dataclass(frozen=True)
class Folding:
    enabled: bool = True
    # The 15% unallocated native capacity floor allows selected routes
    # with zero reference requests to accept a later pulse. Where the
    # known reference demand is higher, reserve 10% above that demand.
    # These scenario assumptions absorb untracked client demand and
    # preserve basal allocation at the selected preparation.
    free_fraction: float = 0.15
    reserve_fraction: float = 0.10
    cyt_atp_half_mM: float = 0.10
    matrix_atp_half_mM: float = 0.10
    reference_atp_mM: float = 0.50  # nominal working ATP scale for both pools

    def __post_init__(self):
        if not all(math.isfinite(v) and v > 0.0 for v in (
            self.cyt_atp_half_mM, self.matrix_atp_half_mM, self.reference_atp_mM,
        )) or not 0.0 <= self.free_fraction <= 1.0 or not (
            math.isfinite(self.reserve_fraction) and self.reserve_fraction >= 0.0
        ):
            raise ValueError("Folding requires positive ATP scales and valid capacity fractions")

    def program(self, genes, reference_active_u, reference_request_u_h, *, lengths_aa=None):
        """Compile fixed client and machinery order from the shared cell layout."""
        genes = tuple(genes)
        if len(set(genes)) != len(genes):
            raise ValueError("Each folding client must appear once")
        reference = np.asarray(reference_request_u_h, dtype=float)
        if reference.shape != (len(genes),) or not np.all(np.isfinite(reference) & (reference >= 0.0)):
            raise ValueError("Give one positive or zero reference request per selected gene")
        if lengths_aa is None:
            lengths = np.full(len(genes), 400.0)
        elif isinstance(lengths_aa, Mapping):
            lengths = np.asarray([lengths_aa[gene] for gene in genes], dtype=float)
        else:
            lengths = np.asarray(lengths_aa, dtype=float)
        if lengths.shape != reference.shape or not np.all(np.isfinite(lengths) & (lengths > 0.0)):
            raise ValueError("Give one positive chain length per selected gene")

        pathways = [CLIENT.get(gene, (None, ())) for gene in genes]
        used = {service for _, route in pathways for service in route}
        services = tuple(m for m in MACHINERY if m.name in used)
        jobs = np.zeros((len(genes), len(services)))
        service_index = {m.name: i for i, m in enumerate(services)}
        for i, (_, route) in enumerate(pathways):
            for name in route:
                j = service_index[name]
                # Boundless runs/delivery_sources uses 400 residues per
                # illustrative T. Scale channel residence relatively on
                # that basis, with a 100-residue minimum encounter time.
                jobs[i, j] = max(0.25, lengths[i] / 400.0) if services[j].length_weighted else 1.0
        needs = jobs > 0.0
        cyt_cost = needs @ np.array([m.cyt_atp for m in services])
        matrix_cost = needs @ np.array([m.matrix_atp for m in services])
        native = np.array([m.cycles_h for m in services])
        per_site = self.free_fraction * native
        if self.enabled:
            reference_sites = _resources(services, reference_active_u) * _service_rate_factors(services, reference_active_u)
            request_per_site = np.divide(
                jobs.T @ reference, reference_sites, out=np.zeros_like(native), where=reference_sites > 0.0,
            )
            per_site = np.maximum(per_site, (1.0 + self.reserve_fraction) * request_per_site)
        return FoldingProgram(
            self, services, jobs, needs, cyt_cost, matrix_cost, per_site,
            np.array([route in ("matrix", "inner_membrane") for route, _ in pathways], dtype=bool),
            np.array(["ost" in steps for _, steps in pathways], dtype=bool),
        )


def _atp_factor(atp_mM, half_mM, reference_mM):
    atp = max(0.0, atp_mM)
    return min(1.0, atp / (half_mM + atp) * (half_mM + reference_mM) / reference_mM)


@dataclass(frozen=True)
class FoldingProgram:
    config: Folding
    services: tuple[Machinery, ...]
    jobs: np.ndarray
    needs: np.ndarray
    cyt_cost: np.ndarray
    matrix_cost: np.ndarray
    capacity_per_site_h: np.ndarray
    mitochondrial: np.ndarray
    glycan_client: np.ndarray

    def flux(
        self, request_u_h, *, active_u, cyt_atp_mM, matrix_atp_mM, cytosol_pl,
        matrix_potential=1.0, er_donor_fraction=1.0,
    ):
        """Grant simultaneous competing passages and charge only completed grants.

        The optional dimensionless boundaries are available mitochondrial
        inner-membrane potential and accessible ER oligosaccharide donor,
        each relative to a permissive preparation. No donor is added to
        the Golgi UDP-sugar pools or used by a non-glycan passage here.
        """
        request = np.maximum(0.0, np.asarray(request_u_h, dtype=float))
        if request.shape != self.cyt_cost.shape:
            raise ValueError("Folding requests must use the compiled gene order")
        if not self.config.enabled:
            return FoldingFlux(np.ones_like(request), request, 0.0, 0.0, {})

        cfg = self.config
        cyt_atp = _atp_factor(cyt_atp_mM, cfg.cyt_atp_half_mM, cfg.reference_atp_mM)
        matrix_atp = _atp_factor(matrix_atp_mM, cfg.matrix_atp_half_mM, cfg.reference_atp_mM)
        energy = np.where(self.cyt_cost > 0.0, cyt_atp, 1.0)
        energy = np.minimum(energy, np.where(self.matrix_cost > 0.0, matrix_atp, 1.0))
        potential = np.where(self.mitochondrial, np.clip(matrix_potential, 0.0, 1.0), 1.0)
        donor = np.where(self.glycan_client, np.clip(er_donor_fraction, 0.0, 1.0), 1.0)
        prep = energy * potential * donor
        demand = self.jobs.T @ (request * prep)
        capacity = (_resources(self.services, active_u) * self.capacity_per_site_h
                    * _service_rate_factors(self.services, active_u))
        grants = np.divide(capacity, demand, out=np.ones_like(demand), where=demand > 0.0)
        # Proportional access at each service with a conservative grant
        # across all services used by a client. Unused offers from another
        # bottleneck remain available on the next RHS evaluation.
        tightest = np.min(np.where(self.needs, grants, 1.0), axis=1, initial=1.0)
        multiplier = prep * tightest
        delivered = request * multiplier
        used = self.jobs.T @ delivered
        scale = cytosol_pl / 1000.0  # fmol per U per viable cell
        cyt_cost = scale * float(delivered @ self.cyt_cost)
        matrix_cost = scale * float(delivered @ self.matrix_cost)
        readouts = {
            "fold_cyt_atp_to_adp_fmol_h": cyt_cost,
            "fold_matrix_atp_to_adp_fmol_h": matrix_cost,
            "fold_delayed_u_h": float((request - delivered).sum()),
            "fold_glycan_passage_u_h": float(delivered @ self.glycan_client),
        }
        for m, wanted, limit, granted in zip(self.services, demand, capacity, used, strict=True):
            readouts[f"fold_{m.name}_demand_u_h"] = wanted
            readouts[f"fold_{m.name}_capacity_u_h"] = limit
            readouts[f"fold_{m.name}_granted_u_h"] = granted
        return FoldingFlux(multiplier, delivered, cyt_cost, matrix_cost, readouts)
