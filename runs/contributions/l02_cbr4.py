"""Q8N4T8 GO:0004316 and GO:0005759 (IEA).

Human mitochondrial KAR structure and biochemical work,
doi:10.1038/ncomms5805, distinguish the NADPH-dependent CBR4
activity from HSD17B8 CoA chemistry. Count assembled HSD17B8₂-CBR4₂
complexes. The C8 thioester stays on the existing matrix ACP, with
no release of CoA, carrier or octanoate. Assume forward reduction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_oxsm import keto
from runs.contributions.l03_p5cs import nadph, nadp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class KetoacylReduction(Component):
    source = (
        "One NADPH per keto group, protons buffered. Synthetic low-load "
        "coefficient includes both sites for 1/T at 1 U NADPH and complex."
    )
    holo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * holo * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(1, donor, spent)],
                   publish_extent=True)


active = cell.stock(matrix, "active_hsd17b8_cbr4", U)
hydroxy = cell.stock(matrix, "three_r_hydroxyoctanoyl_acp", U)
route = KetoacylReduction(holo=active, substrate=keto, product=hydroxy, donor=nadph, spent=nadp)
supply = synthesis(active, 0.05 * U / T, source="Effective import and assembly balanced at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T mean lifetime from l03_oxsm.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, hydroxy: 0 * U}
