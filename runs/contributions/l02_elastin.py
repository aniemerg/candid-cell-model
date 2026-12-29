"""P28300 RHEA:24544. Optional extracellular tropoelastin cohort.

PMID 30108173, mature elastin MS supports heterogeneous linkages.
Select early condensation of an allysine and a remaining lysine.
Unlike a preassigned helix partner, both sites draw from the same
accessible lysine cohort. More oxidation can therefore deplete the
second reactant. Stop before reduction or higher-order condensation.
Count free + occupied + aldehyde + twice links as lysine equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_bmp1 import oxidase
from runs.contributions.l05_cp import oxygen
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElastinOxidation(Component):
    source = (
        "Borrow l02_hydroxyallysine 1 T LOX occupancy at unit O2 and association "
        "at unit enzyme. Use l02_cartilage_lox allocation. Assume "
        "aligned reactants, shared external O2 and buffered water, "
        "0.25/(U T) spontaneous condensation as for collagen."
    )
    enzyme: Stock = reads_amount(U)
    lys: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    link: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    coupling = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * enzyme * lys,
                 per_cycle=[move(1, lys, bound), spend(1, enzyme)])
    oxidize = cycle(rate=turnover * bound * oxygen,
                    per_cycle=[move(1, bound, aldehyde), form(1, enzyme),
                               spend(1, oxygen), form(1, ammonia), form(1, peroxide)], publish_extent=True)
    condense = cycle(rate=coupling * lys * aldehyde,
                     per_cycle=[move(1, aldehyde, link), spend(1, lys)], publish_extent=True)


lys, bound, aldehyde, link = (
    cell.stock(cytosol, "extracellular_tropoelastin_" + state, U)
    for state in ("lys", "lox_lys", "allysine", "dehydrolysinonorleucine")
)
parts: tuple[Component, ...] = (
    ElastinOxidation(enzyme=oxidase, lys=lys, bound=bound, aldehyde=aldehyde,
                     link=link, oxygen=oxygen, ammonia=ammonium, peroxide=peroxide),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (lys, bound, aldehyde, link)}
