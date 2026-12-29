"""Q96FJ0. PMID 18758443, human AMSH-LP recognition of
K63-linked diubiquitin. Restrict to the free cytosolic UBE2N
product. No assigned protein substrate or cleavage of linear or
K48 chains. Count two ubiquitins per substrate and held complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2v1 import chain, ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class K63Recovery(Component):
    source = (
        "One zinc-loaded enzyme per dimer with buffered water. "
        "Use 1/(U T) capture and 0.5/T escape as in l09_ube2v1. "
        "Assume 1 T bound cleavage as for linear diubiquitin at "
        "unit hydrolase. Both products can enter UBA1 or UBA6."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * chain, per_cycle=[move(1, enzyme, bound), spend(1, chain)])
    escape = cycle(rate=release * bound, per_cycle=[move(1, bound, enzyme), form(1, chain)])
    cut = cycle(rate=turnover * bound, per_cycle=[move(1, bound, enzyme), form(2, monomer)],
                publish_extent=True)


active = cell.stock(cytosol, "active_stambpl1", U)
bound = cell.stock(cytosol, "stambpl1_k63_diub", U)
parts: tuple[Component, ...] = (
    K63Recovery(enzyme=active, chain=chain, bound=bound, monomer=ubiquitin),
    Access(pool=active).named("stambpl1_access"),
    Access(pool=bound).named("stambpl1_k63_access"),
    synthesis(active, 0.1 * U / T, source="Assume steady active supply as for USP5."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime and bound protection."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bound: 0 * U}
