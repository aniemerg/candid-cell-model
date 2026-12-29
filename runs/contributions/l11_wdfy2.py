"""Endosomal partition of adipocyte AKT2.

Vary WDFY2 at fixed PI3P and insulin input. Compare endosomal GRP1
activation, free AKT2 availability to AS160 and surface GLUT4. Both
contacts hold a PI3P. The ternary holds one doubly marked AKT2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_cyth3 as grp
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_snx4 import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomeContact(SkaPairing):
    source = (
        "Q96P53 PMID 20189988 adipocytes, early endosomal WDFY2 and "
        "AKT2 localization and AKT2 abundance. Assume one PI3P per "
        "WDFY2 and one recruited AKT2 protected from turnover. Use "
        "SNX4 1/(U T) encounters and 0.5/T dissociation. This tests "
        "stabilization by recruitment without requiring direct binding."
    )


class LocalGrpActivation(Component):
    source = (
        "PMID 22609160 Akt-dependent GRP1 activation. Hypothesize "
        "access of WDFY2-associated AKT2 to the same GRP1 substrate "
        "in endosomes. Borrow both ATP transfers and 0.5/T completion "
        "at unit inputs from l11_cyth3. No intrinsic activity increase."
    )
    local: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * U * T), nonnegative=True)
    activate = cycle(rate=rate * local * substrate * atp,
                     per_cycle=[move(1, substrate, marked), move(2, atp, adp)], publish_extent=True)


free, membrane, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_wdfy2", "early_pi3p_wdfy2", "early_pi3p_wdfy2_active_akt2"))
parts: tuple[Component, ...] = (
    Access(pool=membrane).named("wdfy2_membrane_access"),
    EndosomeContact(first=free, second=product, pair=membrane).named("wdfy2_pi3p_capture"),
    EndosomeContact(first=membrane, second=grp.akt2, pair=held).named("wdfy2_akt2_capture"),
    LocalGrpActivation(local=held, substrate=grp.free, marked=grp.gef, atp=grp.atp_c, adp=grp.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
