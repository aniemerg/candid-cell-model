"""Follow lysosome-delivered cargo through a lipid-sensitive terminal step.

R03 P50897 row 293421 GO:0008474. Human lymphoblast observations
PMID 8816748 support accumulation of protein-derived lipid thioesters.
Allow initial fragmentation before PPT1. Only the final peptide clearance
step is gated here, a testable approximation rather than a universal
requirement for proteolysis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_phagophore import delivered
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TerminalDigestion(Component):
    source = (
        "P50897 EC 3.1.2.22. For a controlled pulse, assume one palmitate "
        "per designated carrier equivalent. The two sorting rates sum to "
        "1/T. Use a synthetic 25 percent acylated fraction, replaceable "
        "by setting fraction to zero or one. Hydrolysis uses implicit water. "
        "Effective lysosomal peptidase activity pools terminal cleavage steps."
    )
    incoming: Stock = reads_amount(U)
    acylated: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    thioesterase: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    fraction = parameter(0.25, within=(0, 1))
    routing = parameter(1 / T, nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    digestion = parameter(1 / (U * T), nonnegative=True)
    acyl = flow(source=incoming, target=acylated, rate=routing * fraction * incoming)
    direct = flow(source=incoming, target=accessible, rate=routing * (1 - fraction) * incoming)
    hydrolyze = cycle(
        rate=removal * thioesterase * acylated,
        per_cycle=[spend(1, acylated), form(1, accessible), form(1, lipid)],
        publish_extent=True,
    )
    digest = flow(source=accessible, target=products, rate=digestion * protease * accessible)


ppt1 = cell.stock(lysosome, "active_ppt1", U)
precursor = cell.stock(lysosome, "ppt1_awaiting_lumen_delivery", U)
protease = cell.stock(lysosome, "terminal_lysosomal_peptidases", U)
acylated = cell.stock(lysosome, "palmitoylated_fragments", U)
accessible = cell.stock(lysosome, "accessible_fragments", U)
lipid = cell.stock(lysosome, "released_palmitate", U)
products = cell.stock(lysosome, "digested_cargo_equivalents", U)
terminal = TerminalDigestion(incoming=delivered, acylated=acylated, accessible=accessible,
                             lipid=lipid, products=products, thioesterase=ppt1, protease=protease)
# Synthetic service times of 1 T at 1 U enzyme, faster than replacement.
parts: tuple[Component, ...] = (
    terminal, Access(pool=delivered).named("lysosome_arrival_access"),
    *(synthesis(s, 0.1 * U / T, source="Assume input of 0.1 U per T.") for s in (precursor, protease)),
    *(degradation(s, 0.1 / T, source="Assume a 10 T lifetime.") for s in (ppt1, protease)),
)
# Incoming + both fragment states + products tracks cumulative arrivals.
start: dict[Stock, Quantity] = {
    precursor: 0.1 * U, ppt1: 1 * U, protease: 1 * U, acylated: 0 * U, accessible: 0 * U,
    lipid: 0 * U, products: 0 * U,
}
