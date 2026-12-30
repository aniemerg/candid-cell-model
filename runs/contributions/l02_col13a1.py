"""R-HSA-8944261. PMID 15005656 identifies trans-Golgi and surface
shedding by furin-family convertases. Select Golgi FURIN as one
candidate. Surface delivery counts intact trimers before any later
shedding. N-terminal membrane remnants count individual chains.
Each occupied trimer sequesters one FURIN from CDH1 and FGF23.

Borrow type III assembly and CDH1 encounter scales. Assume intact
exit and ectodomain secretion at 0.5/T. Lump three successive cuts
into a 3 T committed residence, enzyme protected while bound. Allow
2/T access for free FURIN and intact cargo. Water and pH buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXIIITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944261. Assume 1 U/T at 3 U membrane-inserted COL13A1."


class GolgiFurinAccess(Component):
    source = "Assume two free FURIN pools/T shared across collagen capture and retirement."
    enzyme: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=limit * enzyme, grant=proportional)


class TypeXIIIShedding(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    processing = parameter((1 / 3) / T, nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    availability = share(cargo, capacity=limit * cargo, grant=proportional)
    retain = flow(source=cargo, target=surface, rate=delivery * cargo, publish_total=True)
    bind = cycle(rate=capture * enzyme * cargo, per_cycle=[move(1, cargo, held), spend(1, enzyme)])
    shed = cycle(rate=processing * held,
                 per_cycle=[move(1, held, lumen), form(3, remnant), form(1, enzyme)], publish_extent=True)
    secrete = flow(source=lumen, target=released, rate=delivery * lumen, publish_total=True)


chain, folded, loaded, outbound, golgi, held, surface, lumen, remnant, released = states = tuple(
    cell.stock(cytosol, "col13a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "bound_furin",
                  "surface", "luminal_ectodomain", "golgi_stub", "released")
)
parts: tuple[Component, ...] = (
    # FURIN is shared at its l06_cdh1_cleavage declaration.
    TypeXIIITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xiii_export"),
    TypeXIIIShedding(enzyme=furin, cargo=golgi, held=held, surface=surface,
                     lumen=lumen, remnant=remnant, released=released),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
