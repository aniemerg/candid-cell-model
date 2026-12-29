"""Follow a GM3 pulse from the Golgi to the lysosomal GM2A route.

Compare GALNT1 initiation and HexA product with B4GALNT1 off at
matched donor input. One GalNAc leaves the donor per newly made GM2.
Count GM3, both GM2 locations, surface, GM2A-bound and lysosomal GM3
as separate states of the same backbone.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_galnt1 import donor
from runs.contributions.l02_gm2a import gm2
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GangliosideTransfer(Component):
    source = (
        "Q00973 RHEA:12588. PMID 7890749 catalytic-domain fusion and "
        "cell extracts support GM3 preference. UniProt reports apparent "
        "Km 500 micromolar for GM3, 40 for lactosylceramide. The lower "
        "Km alone cannot rank product fluxes. Select GM3 only with "
        "synthetic 1 U midpoint, linear UDP-GalNAc and 1/T turnover at "
        "unit donor and saturating acceptor. Assume buffered protons, "
        "2 T outward transit then 2 T endolysosomal delivery with no "
        "further glycan extension. GALNT15 allocates donor."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    lysosomal: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    extend = cycle(rate=activity * enzyme * donor * precursor / (precursor + 1 * U),
                   per_cycle=[move(1, donor, released), move(1, precursor, product)],
                   publish_extent=True)
    expose = flow(source=product, target=surface, rate=secretion * product)
    reclaim = flow(source=surface, target=lysosomal, rate=entry * surface, publish_total=True)


enzyme = golgi_stock("active_b4galnt1")
precursor = golgi_stock("gm3")
product = golgi_stock("gm2")
surface = cell.stock(cytosol, "surface_gm2", U)
route = GangliosideTransfer(enzyme=enzyme, donor=donor, precursor=precursor, released=udp,
                            product=product, surface=surface, lysosomal=gm2)
supply = synthesis(enzyme, 0.05 * U / T, source="Effective Golgi delivery balanced at unit enzyme.")
loss = degradation(enzyme, 0.05 / T, source="Borrow GALNT1 synthetic 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U, product: 0 * U, surface: 0 * U}
