"""UPB-O43681-Q9Y6X1. RAMP4 is a third tail-anchored client of TRC40.

PMID 18477612 (Favaloro et al. 2008, J Cell Sci; in vitro insertion
into ER-derived membranes): RAMP4 (SERP1) and Sec61 beta both bind
TRC40 (GET3) after synthesis and need it and ATP for membrane
insertion, unlike cytochrome b5. PMID 17382883 (Stefanovic and Hegde
2007, Cell) identified TRC40 as the targeting factor. No insertion
rate per TRC40 was measured.

The association is carrier and cargo. A targetable SERP1 pulse loads
onto the same ATP-bound TRC40 dimers (l11_bag6 atpase) that carry
VAMP2 (l11_bag6) and SEC61B (l06_sec61b), and is released into the ER
membrane at the WRB-CAML receptor (l11_bag6 receptor), returning the
dimer with ADP and phosphate. The supported consequence for another
route is competition: while SERP1 is supplied, fewer free dimers are
available, so VAMP2 reaches SNAP23 and STX4 later and SEC61B reaches
its translocon partners later. Inserted SERP1 is counted and has no
consumer yet. Its reported association with the Sec61 translocon
under ER stress is not modeled.

Assumed: upstream SGTA and BAG6 handoff is complete for this cohort,
as l06_sec61b assumes. One effective ATP per dimer round trip. The
receptor is read and not held, pooling docking and return into one
step. Count one SERP1, one dimer and one ATP in the loaded state.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bag6 import atpase, receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailAnchorDelivery(Component):
    source = (
        "PMID 18477612. Borrow the l06_sec61b values so the two "
        "clients differ by supply alone: 1/(U U T) loading at unit "
        "client, dimer and ATP, and 1/(U T) insertion at unit "
        "WRB-CAML. Illustrative, not measured."
    )
    client: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * client * carrier * atp,
                 per_cycle=[move(1, client, loaded), spend(1, carrier), spend(1, atp)])
    insert = cycle(rate=insertion * loaded * receptor,
                   per_cycle=[move(1, loaded, inserted), form(1, carrier), form(1, adp),
                              form(1, pi)],
                   publish_extent=True)


client, loaded, inserted = states = tuple(
    cell.stock(cytosol, name, U) for name in ("targetable_serp1", "serp1_trc40_atp", "er_serp1")
)
parts: tuple[Component, ...] = (
    TailAnchorDelivery(client=client, carrier=atpase, loaded=loaded, receptor=receptor,
                       inserted=inserted, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l01b_get3_serp1_delivery"),
)
# Compare inserted VAMP2 and SEC61B at equal TRC40 with and without a
# SERP1 pulse. Implemented and parse-checked only, not yet run.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
