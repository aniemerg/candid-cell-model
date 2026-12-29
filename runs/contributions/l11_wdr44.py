"""Compare Rabin8 delivery to basal sites at matched Rab11A-GTP and
different AKT1 activity. Both bound pools retain one GTP-loaded Rab.
Marked WDR44, free or bound, retains one phosphate from ATP. Limit to
an initial pulse before phosphatase reset or scaffold turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l04_brf1_akt import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_arhgap1 import EndosomalGapRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WdrSelection(EndosomalGapRecruitment):
    source = (
        "Q5JSH3 PMID 31204173 AKT stabilizes Rab11A-WDR44 binding "
        "in the ciliary effector switch. Assume mutually exclusive "
        "occupancy with Rabin8 and FIP3 routes. Borrow p50RhoGAP "
        "1/(U T) docking and 2 T dwell, assume twofold longer dwell "
        "after modification. No hydrolysis during binding. Hepatocyte "
        "34600 copies/cell (PMID 35579278 EV2 Tab3 row 6149) cannot "
        "set accessible ciliary fraction or U."
    )


class WdrMark(Component):
    source = (
        "PMC7457226 S342/S344 region. Model a single sufficient AKT1 "
        "phosphorylation on free WDR44 without assigning site order "
        "or requiring double occupancy. Assume 1 T at unit inputs."
    )
    effector: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * effector * atp,
                 per_cycle=[move(1, effector, product), move(1, atp, adp)], publish_extent=True)


free, marked, held, stable = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_wdr44", "phospho_wdr44", "rab11a_gtp_wdr44", "rab11a_gtp_phospho_wdr44",
    )
)
parts: tuple[Component, ...] = (
    WdrMark(effector=free, product=marked, kinase=active, atp=atp_c, adp=adp_c),
    Access(pool=free).named("wdr44_access"),
    WdrSelection(rab=rab, free=free, held=held).named("wdr44_docking"),
    WdrSelection(rab=rab, free=marked, held=stable, escape=0.25 / T).named("phospho_wdr44_docking"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, held, stable)}
