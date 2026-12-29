"""R-HSA-9913339. Start from the existing laminin-211 and
dystrophin anchor. PMID 11069112 shows a splice-dependent second
syntrophin site on alpha-dystrobrevin. Select the single-site form
and one alpha1-syntrophin, leaving direct dystrophin sites unresolved.

Assume ordered recruitment with reverse-order release and stable
surface attachment while occupied. Borrow 1/(U T) association and
0.1/T release from the dystrophin model. DTNA occupancy temporarily
withholds this anchor from nidogen attachment and dystrophin exchange.
Each complex holds one DAG1 pair, laminin, dystrophin and DTNA.
Only the final state holds syntrophin. Use finite muscle protein pulses.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dystrophin import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DystrobrevinRecruitment(Component):
    source = __doc__
    anchor: Stock = reads_amount(U)
    dtna: Stock = reads_amount(U)
    snta: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    recruit = cycle(rate=capture * anchor * dtna,
                    per_cycle=[move(1, anchor, scaffold), spend(1, dtna)], publish_extent=True)
    detach = cycle(rate=release * scaffold, per_cycle=[move(1, scaffold, anchor), form(1, dtna)])
    dock = cycle(rate=capture * scaffold * snta,
                 per_cycle=[move(1, scaffold, assembled), spend(1, snta)], publish_extent=True)
    undock = cycle(rate=release * assembled, per_cycle=[move(1, assembled, scaffold), form(1, snta)])


dtna, snta, scaffold, assembled = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "dtna_one_syntrophin_site", "available_snta1", "dgc_lm211_dtna", "dgc_lm211_dtna_snta1",
    )
)
route = DystrobrevinRecruitment(anchor=anchored, dtna=dtna, snta=snta, scaffold=scaffold, assembled=assembled)
# l01_dmd_snta1 and l02_sntg2_dtna also draw on the vacant-site
# complex, so the pool is allocated between them.
parts: tuple[Component, ...] = (route, Access(pool=scaffold).named("dgc_dtna_site_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
