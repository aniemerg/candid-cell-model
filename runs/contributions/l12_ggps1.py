"""O95749 GO:0004311 RHEA:17653. PMID 16698791, human GGPS1
structure and product inhibition. Count active hexamer equivalents and
assume rapid inhibitory occupancy by free GGPP. Apparent half-inhibition
at 1 U set to the prenylation reference pool, not a measured Ki.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dolichol import fpp, ipp, ppi
from runs.contributions.l05_ggtase import ggpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TransExtension(Component):
    source = (
        "Match unopposed DHDDS chain flux at 1 U FPP and 16 U IPP "
        "without feedback. Use one C5 per C15 rather than a C95 chain. "
        "Limit each shared substrate to one pool per T with proportional "
        "allocation. Mg implicit. PPi joins other chain extension products."
    )
    enzyme: Stock = reads_amount(U)
    starter: Stock = reads_amount(U)
    units: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    fpp_access = share(starter, capacity=ceiling * starter, grant=proportional)
    ipp_access = share(units, capacity=ceiling * units, grant=proportional)
    activity = parameter(0.0625 / (U * U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    extend = cycle(
        rate=activity * enzyme * starter * units / (1 + inhibition * product),
        per_cycle=[spend(1, starter), spend(1, units), form(1, product), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ggps1_hexamer", U)
extension = TransExtension(enzyme=active, starter=fpp, units=ipp, product=ggpp, released=ppi)
supply = synthesis(active, 0.25 * U / T, source="Assume matched supply with DHDDS at unit start.")
loss = degradation(active, 0.25 / T, source="Borrow DHDDS model turnover for comparison.")
parts: tuple[Component, ...] = (extension, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
