"""Optional ER HHAT pulse after the DHH self-cleavage step.

Compare palmitoyl-CoA demand and delivery of intact versus dual-lipid
cargo with HHAT omitted. Every new N-fragment state counts once toward
DHH and ER cholesterol totals and holds one additional palmitoyl unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_dhh import modified
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DhhPalmitoylation(Component):
    source = (
        "Q5VTY9 RHEA:59528. PMC4006744 supports direct DHH "
        "palmitoylation. PMID 18534984 purified HHAT with Sonic "
        "Hedgehog, UniProt donor Km 3 micromolar, mass-specific "
        "Vmax 0.21 pmol/min/mg. Select the processed DHH form only. "
        "Assume accessible ER donor at 3 micromolar per U, unit "
        "fragment turnover 1/T at saturating donor and unit HHAT, "
        "buffered protons, one COPII slot and rapid Golgi processing. "
        "No inference of extracellular release or signaling."
    )
    enzyme: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * fragment * donor / (donor + 1 * U),
                   per_cycle=[move(1, fragment, product), move(1, donor, released)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_hhat", U)
product, loaded, outbound, golgi, surface = (
    cell.stock(cytosol, "dual_lipid_dhh_" + state, U)
    for state in ("er", "copii", "outbound", "golgi", "surface")
)
route = DhhPalmitoylation(enzyme=enzyme, fragment=modified, donor=acyl_c, released=coa, product=product)
export = coat.Budding(cargo=product, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("dual_dhh_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("dual_dhh_surface")
supply = synthesis(enzyme, 0 * U / T, source="Conditional HHAT pulse.")
loss = degradation(enzyme, 0.05 / T, source="Borrow AWAT2 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (route, export, delivery, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, product, loaded, outbound, golgi, surface)}
