"""PMID 25684205. In cultured cells GABARAP recruits CRL3-KBTBD6/7
to vesicles for TIAM1 degradation and limits RAC1 activation. Count one
competent heterodimer per paired core. Treat available GABARAP as
vesicle-accessible, competing with kinesin loading. Only free TIAM1
is exposed here. Lipid-bound forms retain their existing protection.
Basal free loss remains a separate background. Follow RAC1-GTP and
count TIAM1 in both lipid states, free, tagged, busy and peptides.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_kif5a import adaptor as gabarap
from runs.contributions.l01_tiam1 import free as tiam
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Assembly, core_c
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VesicleRecruitment(InhibitorBinding):
    source = (
        "Assume one accessible GABARAP recruits a CRL3 heterodimer set "
        "in 1 T at unit partner with 2 T residence. Borrow reversible "
        "binding scales only. Protect the recruited ligase from basal loss."
    )


class KbtbdPair(InhibitorBinding):
    source = (
        "PMID 25684205 heterodimer requirement. Assume 1 T unit "
        "association and 2 T residence before commitment to CUL3."
    )


class TiamCapture(PerRecognition):
    source = (
        "One free TIAM1 per localized heterodimer. Borrow PER1 1 T "
        "unit encounter and transfer, 2 T escape. Reserve GABARAP "
        "and CRL3 until release or tagging. Count bound TIAM1 in "
        "addition to both lipid-associated populations."
    )


six = cell.stock(cytosol, "available_kbtbd6", U)
seven = cell.stock(cytosol, "available_kbtbd7", U)
bound = cell.stock(cytosol, "gabarap_crl3_kbtbd6_kbtbd7_tiam1", U)
pair, active, localized, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "kbtbd6_kbtbd7_pair", "crl3_kbtbd6_kbtbd7", "gabarap_crl3_kbtbd6_kbtbd7",
        "tagged_tiam1", "proteasome_tiam1", "tiam1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    *(synthesis(s, 0 * U / T, source="Optional free adaptor pulse.") for s in (six, seven)),
    KbtbdPair(inhibitor=six, partner=seven, bound=pair),
    Access(pool=pair).named("kbtbd6_pair_access"),
    Access(pool=localized).named("kbtbd6_local_access"),
    Access(pool=bound).named("kbtbd6_tiam1_access"),
    Assembly(core=core_c, adaptor=pair, active=active).named("assemble_kbtbd7"),
    Access(pool=active).named("kbtbd7_access"),
    degradation(active, 0.1 / T, source="Borrow idle CRL3 lifetime of 10 T."),
    VesicleRecruitment(inhibitor=active, partner=gabarap, bound=localized),
    TiamCapture(ligase=localized, package=donor, client=tiam, bound=bound, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_tiam1"),
    Process(bound=busy, free=free, products=products).named("process_tiam1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (six, seven, bound, pair, active, localized, tagged, busy, products)}
