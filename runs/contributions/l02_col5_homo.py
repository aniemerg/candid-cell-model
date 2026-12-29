"""CPX-1729. PMID 9765282 recombinant pro-alpha1(V) processing.
Track only BMP1 N-terminal cuts, with C-terminal status unresolved.
At fixed COL5A1, decreasing COL5A2 leaves chains for homotrimers,
which can still occupy COPII and BMP1. Count three alpha1 chains
per trimer throughout and one BMP1 per held trimer. Each completed
trimer adds three fragments to the common alpha1 fragment pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_col5a1 import a1, bmp1, fragment
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HomotrimerV(Component):
    source = (
        "Borrow type II cubic assembly scale 1 U/T at 3 U chain. "
        "Use type V secretion and capture rates. Assume processive "
        "retention for three cuts at 1 T each, lumped into one exit."
    )
    chain: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    cut: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    assembly = parameter((1 / 27) / (U * U * T), nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter((1 / 3) / T, nonnegative=True)
    assemble = cycle(rate=assembly * chain * chain * chain,
                     per_cycle=[spend(3, chain), form(1, folded)], publish_extent=True)
    secrete = flow(source=golgi, target=outside, rate=secretion * golgi)
    engage = cycle(rate=encounter * enzyme * outside,
                   per_cycle=[spend(1, enzyme), move(1, outside, held)])
    cleave = cycle(rate=turnover * held,
                   per_cycle=[form(1, enzyme), move(1, held, cut), form(3, fragment)],
                   publish_extent=True)


folded, loaded, outbound, golgi, outside, held, cut = states = tuple(
    cell.stock(cytosol, "col5_homotrimer_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "outside", "bmp1_bound", "n_processed")
)
parts: tuple[Component, ...] = (
    HomotrimerV(chain=a1, folded=folded, golgi=golgi, outside=outside,
                enzyme=bmp1, held=held, cut=cut, fragment=fragment),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("col5_homotrimer_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
