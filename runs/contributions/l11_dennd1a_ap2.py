"""AP2-associated DENND1A recruits GDP-Rab35 during cargo entry.

At fixed Rab35 and insulin input vary coated AP2 supply. Compare
Rab5-dependent membrane entry and Rab35-dependent recycling. Docked
holds a pT156 AP2 vesicle and one unmarked GEF. Exchange returns the
vesicle for GAPVD1 capture and the GEF for AKT marking or reuse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dennd1a import gef, inactive, active, gtp, gdp
from runs.contributions.l11_gapvd1 import coated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ConnecdennDock(SkaPairing):
    source = (
        "Q8TEH3 PMID 17182770 neuronal coated vesicles and AP2 "
        "alpha-ear interaction. Assume one unmarked GEF per coated "
        "patch, mutually exclusive with GAPVD1 during recruitment. "
        "Borrow 1/(U T) AP2 encounters and 0.5/T escape."
    )


class PatchExchange(Component):
    source = (
        "PMID 20159556 Rab35 activation in endosomal traffic. Assume "
        "one productive encounter at basal DENND1A catalytic scale "
        "per docking episode. Rapid dissociation after exchange. "
        "l11_rab5c shares AP2 patches and l11_dennd1a shares GDP-Rab35."
    )
    complex_: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=turnover * complex_ * resting * donor,
                     per_cycle=[move(1, resting, loaded), move(1, donor, displaced),
                                move(1, complex_, free), form(1, patch)], publish_extent=True)


docked = cell.stock(cytosol, "dennd1a_ap2_vesicle", U)
parts: tuple[Component, ...] = (
    Access(pool=gef).named("dennd1a_binding_marking_or_loss"),
    Access(pool=docked).named("dennd1a_ap2_exit"),
    ConnecdennDock(first=gef, second=coated, pair=docked),
    PatchExchange(complex_=docked, free=gef, patch=coated, resting=inactive, loaded=active,
                  donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
