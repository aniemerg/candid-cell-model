"""P50454 SERPINH1 (HSP47). Leaving the ER with procollagen and
coming back.

l02_hsp47 releases HSP47 at ER exit, following mouse osteoblast
imaging, and leaves post-ER release open. PMID 15308636 (HepG2,
brefeldin A, proteomics, GO:0005793 IDA) finds HSP47 among proteins
that accumulate in ERGIC membranes when cycling is blocked, so some
HSP47 does leave the ER and return. Its RDEL end is a retrieval
signal. The share that escorts is not measured.

Coded as a second exit for the same held trimers. The trimer takes
its coat slot as before, but its HSP47 goes to an ERGIC pool instead
of back to the ER. From there it returns through shared COPI
capacity and ARF1, the route ERp44 uses. What is redistributed is
HSP47 itself. Under a high procollagen load or scarce COPI, free ER
HSP47 falls, so later trimers of types I, III and IV wait unescorted
and competing COPI cargo is delayed.

Release in the ERGIC is taken as immediate on arrival, with pH and
the KDEL receptor buffered. Count HSP47 across ER free, held, ERGIC,
COPI-coated and inbound forms. The hepatocyte total of 1.25e6
copies per cell (PMID 35579278) spans all of these and is not
mapped to U.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copi as back
from runs.contributions.l02_hsp47 import active, escorts
from runs.contributions.l11_arf1 import active as arf
from runs.contributions.l11_copii import free as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EscortedExit(Component):
    source = (
        "Assumed. One third of the 1.35/(U T) protected handoff of "
        "l02_hsp47, so about a quarter of exits are escorted at "
        "equal access. A replaceable split, not a measurement."
    )
    held: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    export = parameter(0.45 / (U * T), nonnegative=True)
    leave = cycle(rate=export * held * coat,
                  per_cycle=[move(1, held, loaded), spend(1, coat), form(1, escort)],
                  publish_extent=True)


ergic, coated, inbound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ergic_serpinh1", "copi_serpinh1", "inbound_serpinh1",
))
parts: tuple[Component, ...] = (
    back.CopiRetrieval(arf=arf, donor=ergic, free=back.free, coated=coated, inbound=inbound,
                       destination=active, recognition=0.5 / (U * U * T)).named("l02_hsp47_retrieval"),
    *(EscortedExit(held=held, coat=coat, loaded=loaded,
                   escort=ergic).named("l02_hsp47_escort_" + label)
      for label, (held, loaded) in escorts.items()),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
