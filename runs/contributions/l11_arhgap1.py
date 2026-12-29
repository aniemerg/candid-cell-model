"""Move XPO7-delivered p50RhoGAP to the Rab11 compartment.
Compare TFRC apposition, RhoA reset and CDC42 effector recruitment
at matched delivery. Bound retains one GAP and one GTP-loaded Rab.
Only CDC42 hydrolyzes here, returning GDP form and one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l08_xpo7 import gap, ExportedGap
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_fgd5 import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalGapRecruitment(Component):
    source = (
        "PMID 16380373 endosomal Rab11-p50RhoGAP proximity and "
        "transferrin receptor localization. Choose one Rab11A-GTP "
        "per GAP and assume reversible docking precludes other Rab11 "
        "effectors and the cytosolic RhoA reaction while occupied. "
        "Borrow DENND5A 1/(U T) capture and 2 T dwell."
    )
    rab: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=capture * free * rab, per_cycle=[move(1, free, held), spend(1, rab)])
    leave = cycle(rate=escape * held, per_cycle=[move(1, held, free), form(1, rab)])


class EndosomeCdc42Reset(ExportedGap):
    source = (
        "Q07960 PMID 8253717 CDC42 GAP activity. Assume the recruited "
        "form accesses uncomplexed CDC42 at the XPO7 RhoA rate of "
        "1/(U T), buffered water. Rab binding localizes enzyme without "
        "assuming allosteric activation."
    )


held = cell.stock(cytosol, "endosomal_rab11a_gtp_arhgap1", U)
parts: tuple[Component, ...] = (
    Access(pool=gap).named("arhgap1_docking_or_loss"),
    EndosomalGapRecruitment(rab=rab, free=gap, held=held),
    EndosomeCdc42Reset(enzyme=held, active=gtp, resting=gdp, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {held: 0 * U}
