"""R-HSA-2467633. Cryo-EM extracellular ternary complex 1:1:1
(PMID 37252960). Follow ligand recruitment to preassociated muscle
LRP4:MuSK pairs. Select neural Z+ agrin as the high activity cohort
(PMID 17012237). Omit weak Z- recruitment in this limit. Do not
equate ligand occupancy with MuSK phosphorylation or clustering.

Assume stable receptor pairs over the pulse. Use the Z- dystroglycan
reference 1/(U T) capture and 0.1/T release with 2/T shared ligand
access. Increasing available pairs can reduce Z+ capture on DAG1
and free contacts for laminin. Count Z+ across extracellular, DAG1
and ternary stocks. One LRP4 and MuSK in each free or occupied pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_agrn_dag1 import plus
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AgrinLRP4(Component):
    source = __doc__
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)
    bind = cycle(rate=capture * ligand * receptor,
                 per_cycle=[move(1, receptor, ternary), spend(1, ligand)], publish_extent=True)
    detach = cycle(rate=release * ternary,
                   per_cycle=[move(1, ternary, receptor), form(1, ligand)], publish_extent=True)


pair = cell.stock(cytosol, "sarcolemma_lrp4_musk", U)
bound = cell.stock(cytosol, "sarcolemma_agrn_zplus_lrp4_musk", U)
route = AgrinLRP4(ligand=plus, receptor=pair, ternary=bound)
parts: tuple[Component, ...] = (
    route,
    # Agrin capture here and the PDZRN3 contact in l12b_pdzrn3_musk both claim
    # these surface receptor pairs, which carried no allocation policy. Add
    # the one policy here, in the owner's file, at the usual two uses per T.
    Access(pool=pair).named("sarcolemma_lrp4_musk_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, bound: 0 * U}
