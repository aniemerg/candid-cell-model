"""CPX-1728. PMID 15136578 supports the three-chain type V variant
and BMP1 cleavage within the alpha3 N-terminal region. Model only
that cut. Keep alpha1 and C-terminal processing unresolved. The
result retains all three chains and one fewer alpha3 fragment.

At fixed COL5A1 and COL5A2 vary assembly-ready COL5A3. Compare
canonical V export, V/XI hybrid assembly and BMP1 allocated to LOX.
Count one of each chain in every trimer state, and one BMP1 in held.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col5a1 import a1, a2, bmp1
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThreeChainTypeV(Component):
    source = (
        "Assume 1 U/T assembly at stoichiometric unit inputs as for "
        "type V variant 1. Borrow 2 T secretion and 1 T per BMP1 cut. "
        "Assume unincorporated alpha3 survives 10 T on average."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=assembly * first * second * third,
                     per_cycle=[spend(1, first), spend(1, second), move(1, third, folded)],
                     publish_extent=True)
    secrete = flow(source=golgi, target=outside, rate=secretion * golgi)
    engage = cycle(rate=encounter * enzyme * outside,
                   per_cycle=[spend(1, enzyme), move(1, outside, held)])
    cleave = cycle(rate=turnover * held,
                   per_cycle=[form(1, enzyme), move(1, held, cut), form(1, fragment)], publish_extent=True)


a3, folded, loaded, outbound, golgi, outside, held, cut, fragment = states = tuple(
    cell.stock(cytosol, "col5a3_" + name, U) for name in (
        "er_chain", "er_trimer", "loaded", "outbound", "golgi", "outside",
        "bmp1_complex", "alpha3_cut", "n_fragment",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=a1).named("col5a1_trimer_choice"),
    Access(pool=a3).named("col5a3_assembly_access"),
    ThreeChainTypeV(first=a1, second=a2, third=a3, folded=folded, golgi=golgi, outside=outside,
                    enzyme=bmp1, held=held, cut=cut, fragment=fragment),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("col5a3_export"),
    synthesis(a3, 0 * U/T, source="Optional assembly-ready ER input."),
    degradation(a3, 0.1/T, source=ThreeChainTypeV.source),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
