"""R-HSA-2396395, PMID 10022829 recombinant C-terminal domains.
Select matrix perlecan exposing intact domain V to ligand-competent
alpha-dystroglycan. Assume adequate calcium and one occupied contact
per surface complex as in l02_sarcolemma. Ignore multiple simultaneous
ligands on longer matriglycan chains and isolated domain fragments.

With equal delivered receptors and agrin input, increasing perlecan
can reduce agrin or laminin occupancy. Use the existing receptor
allocation. Each new complex contains one perlecan and one DAG1 pair.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_sspn import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PerlecanDAG1(ProteoglycanRetention):
    source = (
        "R-HSA-2396395. Assume 1/(U T) capture and 4 T residence "
        "as for biglycan contacts. No measured relative affinity implied."
    )


perlecan = cell.stock(cytosol, "matrix_perlecan", U)
bound = cell.stock(cytosol, "sarcolemma_dag1_perlecan", U)
route = PerlecanDAG1(core=perlecan, partner=surface, bound=bound)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {perlecan: 0 * U, bound: 0 * U}
