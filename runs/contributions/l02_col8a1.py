"""R-HSA-8944218. PMID 14990571 recombinant alpha1(VIII) and
alpha2(VIII) formed secreted homotrimers independently. Follow separate
cohorts, excluding mixed assemblies. Apply their proposed four-trimer
model as a conditional extracellular assembly endpoint. Location of
initial higher-order assembly is an assumption. No lattice prediction.

Hold COL8A1 fixed while varying COL8A2. Both compete with other cargo
through the same coat. Each assembled unit contains twelve chains,
each transport intermediate three, each loaded trimer one coat slot.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeVIIITrimer(ProcollagenHomotrimer):
    source = "PMID 14990571. Borrow type III effective folding rate 1 U/T at 3 U chain."


class TypeVIIICluster(Component):
    source = (
        "PMID 14990571 proposed tetrahedron. Assume 2 T secretion as "
        "for type X. Use an effective four-partner rate normalized "
        "to consume 1 U/T of secreted trimers at 1 U, intermediates implicit."
    )
    golgi: Stock = reads_amount(U)
    secreted: Stock = reads_amount(U)
    unit: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(0.25 / (U * U * U * T), nonnegative=True)
    secrete = flow(source=golgi, target=secreted, rate=transit * golgi)
    cluster = cycle(rate=assembly * secreted * secreted * secreted * secreted,
                    per_cycle=[spend(4, secreted), form(1, unit)], publish_extent=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
# ER chains by gene, for the mixed trimers of l02_col8a2_mixed.
chains: dict[str, Stock] = {}
for gene in ("col8a1", "col8a2"):
    chain, folded, loaded, outbound, golgi, secreted, unit = states = tuple(
        cell.stock(cytosol, gene + "_" + label, U)
        for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "secreted", "cluster")
    )
    chains[gene] = chain
    parts += (
        # Homotrimers here and mixed trimers elsewhere draw on each chain.
        Access(pool=chain).named(gene + "_chain_access"),
        TypeVIIITrimer(chain=chain, trimer=folded).named(gene + "_assembly"),
        Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                arrived=golgi).named(gene + "_export"),
        TypeVIIICluster(golgi=golgi, secreted=secreted, unit=unit).named(gene + "_cluster"),
    )
    start.update({s: 0 * U for s in states})
