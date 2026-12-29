"""Supply luminal B12 and vary unoccupied intrinsic factor.
Compare Cubam pit use and ABCD4 export. Count one B12 and one
carrier in each cargo, docked, loaded, delivered and lysosomal
complex. Released carrier stays separate from apical input.
Free lysosomal vitamin also receives the CD320 cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cubam import cargo, delivered
from runs.contributions.l08_zinc import lysosome, acid
from runs.contributions.l10_tcn2 import vitamin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntrinsicFactor(Component):
    source = (
        "P27352 PMIDs 14695536 and 20237569 CBLIF binding and "
        "cubilin recognition. Assume one B12 per carrier retained "
        "through uptake. PMID 3976892 ileal explant study reports "
        "partial release at acidic pH. Test delayed dissociation "
        "after endosomal transfer with ABCD4 removal limiting "
        "rebinding. Use exchangeable acid as a permissive proxy, "
        "without a pH calibration. Assume Cubam 1 T loading and transit, "
        "2 T release at unit acid. Track emptied IF before degradation."
    )
    carrier: Stock = reads_amount(U)
    offered: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * carrier * offered,
                 per_cycle=[move(1, offered, cargo), spend(1, carrier)])
    arrive = flow(source=endosomal, target=complexed, rate=transit * endosomal)
    dissociate = cycle(rate=release * complexed * acid / (1 * U + acid),
                       per_cycle=[move(1, complexed, released), form(1, empty)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_lumen_intrinsic_factor", U)
offered = cell.stock(cytosol, "apical_lumen_free_b12", U)
complexed = cell.stock(lysosome, "intact_if_b12", U)
empty = cell.stock(lysosome, "released_intrinsic_factor", U)
parts: tuple[Component, ...] = (
    IntrinsicFactor(carrier=carrier, offered=offered, cargo=cargo, endosomal=delivered,
                    complexed=complexed, acid=acid, released=vitamin, empty=empty),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, offered, complexed, empty)}
