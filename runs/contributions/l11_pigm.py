"""Compare dolichyl-P-mannose use and PIGN substrate at equal added
PIGM transcript with varied inserted PIGX. Newly assembled units add
to the existing active background. Include its independent supply and
loss in the complex balance. Count one SEC61 and ribosome per busy unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l05_pigw import complex_m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PigInsertion(entry.LuminalTransit):
    source = (
        "Q9H3S5 PMID 11226175 ER PIGM with luminal catalytic domain. "
        "Assume one 1 T SEC61 engagement per multipass insertion "
        "and 1/(U² T) targeting as for EMC6. Product is inserted."
    )


class PigPair(Component):
    source = (
        "PMID 15635094 mammalian PIGM level below 10% in absence "
        "of PIGX. Use the direction of stabilization only. Assume "
        "one of each per active set and irreversible 1 T assembly "
        "at unit inputs. l05_pigw owns active turnover and both "
        "mannose transfers, including dolichyl phosphate return."
    )
    catalytic: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * catalytic * partner,
                     per_cycle=[move(1, catalytic, active), spend(1, partner)], publish_extent=True)


message, inactive, busy, inserted, partner = states = tuple(cell.stock(cytosol, name, U) for name in (
    "pigm_mrna", "inactive_pigm_mrna", "pigm_sec61_80s", "er_free_pigm", "er_free_pigx",
))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("pigm_decay"),
    PigInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=inserted),
    PigPair(catalytic=inserted, partner=partner, active=complex_m),
    Access(pool=inserted).named("pigm_access"),
    Access(pool=partner).named("pigx_access"),
    degradation(inserted, 1 / T, source="Assume orphan lifetime matches unit assembly delay."),
    synthesis(partner, 0 * U / T, source="Optional excess PIGX pulse beyond basal complex supply."),
    degradation(partner, 0.1 / T, source="Borrow assembled 10 T lifetime for free partner."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
