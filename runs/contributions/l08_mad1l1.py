"""Generate a diffusible checkpoint signal before stable attachment.

Q9Y6D9, PMID 18981471. PMID 19719327 shows acceleration of open
MAD2 conversion to CDC20-bound closed MAD2 by a MAD1:closed-MAD2
template. Count active template sites, each already holding one closed
MAD2 distinct from the substrate. Only the catalyzed increment is tracked.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_knl import kmn
from runs.contributions.l08_mad2l1 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mad1Template(Component):
    source = (
        "Use assembled but unengaged KMN as a proxy for signaling sites. "
        "Assume rapid sparse template docking with half recruitment at "
        "0.25 U, a quarter of the KNL reference. Other recruitment and "
        "phosphorylation requirements permissive. Assume 1 T conversion "
        "at unit localized template and CDC20."
    )
    sites: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * U * T), nonnegative=True)
    close = cycle(
        rate=activity * template * sites / (half + sites) * substrate * coactivator,
        per_cycle=[move(1, substrate, complexed), spend(1, coactivator)], publish_extent=True,
    )


template = cell.stock(cytosol, "active_mad1l1_closed_mad2_sites", U)
substrate = cell.stock(cytosol, "open_mad2l1", U)
cdc20 = cell.stock(cytosol, "checkpoint_available_cdc20", U)
route = Mad1Template(sites=kmn, template=template, substrate=substrate,
                     coactivator=cdc20, complexed=pair)
supply = synthesis(template, 0 * U / T, source="Supply preformed templates only in mitotic pulse.")
loss = degradation(template, 0.1 / T, source="Assume 10 T active lifetime as for APC/C.")
parts: tuple[Component, ...] = (route, supply, loss)
# Vary template at equal open MAD2, CDC20 and BUBR1:BUB3. Compare
# securin tagging and count one substrate MAD2 per new pair or MCC.
start: dict[Stock, Quantity] = {template: 0 * U, substrate: 0 * U, cdc20: 0 * U}
