"""GAD65 apo sites compete with ALT1 for the PLP made by PNPO.

Compare glutamate sent to GABA versus vesicle filling at fixed GAD1.
Count one PLP per occupied site, four carbons in GABA and one in CO2.
Keep PLP bound over the catalytic pulse, omitting side reactions.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l02_pnpo import plp
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l08_taut import inside as gaba
from runs.contributions.l08_vglut1 import glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Gad65(Component):
    source = (
        "Q05329 RHEA:17785 PMID 8999827 apparent glutamate Km 2.15 mM. "
        "Assume 1 mM per cytosolic U. PMID 1988566 brain extracts "
        "support a recruitable apo-GAD65 fraction. Assume one PLP per "
        "site on assembled dimers, rapid cytosolic access and buffered "
        "protons. Unit loading in 1 T, mean 2 T residence. Choose 1/T "
        "maximal turnover to compare with unit GAD1 substrate flux."
    )
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    half = parameter(2.15 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    load = cycle(rate=binding * apo * cofactor, per_cycle=[move(1, apo, holo), spend(1, cofactor)])
    unload = cycle(rate=release * holo, per_cycle=[move(1, holo, apo), form(1, cofactor)])
    convert = cycle(rate=turnover * holo * substrate / (half + substrate),
                    per_cycle=[move(1, substrate, product), form(1, carbon)], publish_extent=True)


apo = cell.stock(cytosol, "apo_gad2_sites", U)
holo = cell.stock(cytosol, "plp_gad2_sites", U)
route = Gad65(apo=apo, cofactor=plp, holo=holo, substrate=glutamate, product=gaba, carbon=gas)
supply = synthesis(apo, 0 * U / T, source="Optional assembled GAD2 site pulse.")
loss = degradation(apo, 0.1 / T, source="Borrow GAD1 lifetime for unoccupied sites.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=apo).named("cytosol_apo_gad2_sites_shared_draw"))
start: dict[Stock, Quantity] = {apo: 0 * U, holo: 0 * U}
