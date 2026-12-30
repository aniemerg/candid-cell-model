"""Test an ER reductive pulse with shared all-trans retinal.

Compare RBP1 loading and LRAT ester with and without NADPH at fixed
retinal. Each aldehyde recovered returns one retinoid to the free pool
and one reduced pyridine nucleotide to NADP. No alcohol oxidation by
this enzyme is modeled outside the selected reductive window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RetinalReduction(Component):
    source = (
        "Q8TC12 reverse RHEA:25033. PMID 12036956 recombinant human "
        "RalR1 in microsomes, apparent Km 0.23 micromolar NADPH and "
        "0.8 micromolar NADP. PMC3679379 summarizes roughly 50-fold "
        "higher reductive efficiency. Use the reductive direction with "
        "an illustrative 1 U NADPH midpoint, linear retinal and one "
        "turnover/T at unit aldehyde and saturating cofactor. Assume "
        "cytosol-facing ER sites, rapidly accessible retinal, buffered H+."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * aldehyde * donor / (donor + 1 * U),
                   per_cycle=[move(1, aldehyde, alcohol), move(1, donor, released)],
                   publish_extent=True)


enzyme = cell.stock(cytosol, "er_active_rdh11", U)
route = RetinalReduction(enzyme=enzyme, aldehyde=retinal, alcohol=retinol, donor=nadph, released=nadp)
supply = synthesis(enzyme, 0.05 * U / T, source="Assume ER delivery balancing unit active RDH11.")
loss = degradation(enzyme, 0.05 / T, source="Illustrative 20 T ER lifetime as for AWAT2.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=enzyme).named("bl_l11_rdh11_enzyme_access"),
)
