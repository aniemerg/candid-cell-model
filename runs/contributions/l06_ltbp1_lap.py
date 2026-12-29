"""At fixed precursor vary ER LTBP1 and follow COPII competition
with fibrillin export and the existing microfibril storage route.
Each complex retains both prodomains and both mature chains. Count
one transport slot only while coated. No mature ligand is released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l06_ltbp1 import latent
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatentAssembly(Component):
    source = (
        "Reactome 99 R-HSA-2395328 PMID 10930463 LTBP recognition. "
        "PMC9033932 Fig 1 TGF-beta precursor assembly and processing. "
        "Select one LTBP1 per folded pro-TGFB1 dimer with luminal "
        "disulfide exchange implicit. Assume 1 T unit-input commitment "
        "and a 1 T effective paired cleavage at unit Golgi FURIN as for "
        "BMP4. Buffer water. Use l11_copii transport and 2 T secretion."
    )
    binding: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    cleavage = parameter(1 / (U*T), nonnegative=True)
    link = cycle(rate=bind * binding * precursor,
                 per_cycle=[move(1, precursor, cargo), spend(1, binding)], publish_extent=True)
    cut = flow(source=golgi, target=processed, rate=cleavage * enzyme * golgi, publish_total=True)


binding, precursor, cargo, loaded, outbound, golgi, processed = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_ltbp1", "er_protgfb1_dimer", "er_ltbp1_protgfb1", "copii_ltbp1_protgfb1",
        "outbound_ltbp1_protgfb1", "golgi_ltbp1_protgfb1", "golgi_ltbp1_lap_tgfb1",
    )
)
parts: tuple[Component, ...] = (
    LatentAssembly(binding=binding, precursor=precursor, cargo=cargo, golgi=golgi,
                   enzyme=furin, processed=processed),
    Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("ltbp1_export"),
    SurfaceDelivery(arrived=processed, exposed=latent).named("ltbp1_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
