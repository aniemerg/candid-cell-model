"""R-HSA-2396079. PMID 8837777 reports overlapping vitronectin
contacts for active PAI-1 and alphaVbeta3 in smooth muscle adhesion.
Resolve exclusive occupancy on matrix-associated vitronectin. Supply
the active conformer over a short window without latency transitions.
Only matrix contacts are tracked. No protease reaction implied.

Assume unit 1/(U T) capture and longer PAI-1 residence (10 versus
2 T) for this comparison. At fixed vitronectin, PAI-1 can leave more
talin-engaged receptor available for tenascin. Count one vitronectin
per complex and one talin and receptor per integrin adhesion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col24a1 import TypeXXIVContact
from runs.contributions.l02_tenascin import engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VitronectinMask(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=limit * site, grant=proportional)
    bind = cycle(rate=capture * ligand * site,
                 per_cycle=[move(1, ligand, bound), spend(1, site)], publish_extent=True)
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, ligand), form(1, site)])


class VitronectinContact(TypeXXIVContact):
    source = "PMID 8837777. Borrow 1/(U T) association and 2 T residence from tenascin."


vtn, active, masked, adhesion = states = tuple(
    cell.stock(cytosol, "matrix_" + label, U)
    for label in ("vitronectin", "active_serpine1", "vtn_serpine1", "vtn_avb3_talin")
)
parts: tuple[Component, ...] = (
    VitronectinMask(ligand=active, site=vtn, bound=masked),
    VitronectinContact(matrix=vtn, receptor=engaged, associated=adhesion),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
