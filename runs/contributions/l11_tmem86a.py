"""At fixed C16 lysoplasmenylcholine compare GPCPD1 choline recovery
as TMEM86A competes with TMEM86B. Count one hexadecanal per GPC and
include both enzymes' extents alongside SGPL1 and PNPLA6 inputs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tmem86b import substrate
from runs.contributions.l12_pnpla6 import gpc
from runs.contributions.l12_sgpl1 import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LysoPlasmalogenase(Component):
    source = (
        "Q8N2M4 RHEA:22544. PMID 36592658 macrophage ER TMEM86A "
        "and lysoplasmalogen turnover. Select the choline-linked C16 "
        "fraction. Borrow illustrative TMEM86B 1 U substrate midpoint "
        "and 2/T maximum with buffered water. Omit LPA effects for "
        "this isoform as uncertain. Share above two substrate pools/T."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    supply = share(lipid, capacity=limit * lipid, grant=proportional)
    turnover = parameter(2 / T, nonnegative=True)
    cleave = cycle(rate=turnover * enzyme * lipid / (1 * U + lipid),
                   per_cycle=[spend(1, lipid), form(1, head), form(1, chain)], publish_extent=True)


active = cell.stock(cytosol, "er_active_tmem86a", U)
parts: tuple[Component, ...] = (
    LysoPlasmalogenase(enzyme=active, lipid=substrate, head=gpc, chain=aldehyde),
    synthesis(active, 0 * U / T, source="Optional ER pulse. Upstream sterol regulation omitted."),
    degradation(active, 0.05 / T, source="Borrow TMEM86B 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
