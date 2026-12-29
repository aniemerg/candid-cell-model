"""At matched total cGMP vary how much initially occupies PDE5A.
Compare cGMP recovery after a cyclase pulse and GMP supply to GUK1.
Bound ligand remains cyclic through catalytic turnovers. Count one
guanine nucleotide in each occupied site in addition to free pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pde1a import gmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import cgmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GafActivation(Component):
    source = (
        "O76074 RHEA:16957. PMID 12554648 recombinant PDE5 reversible "
        "GAF-A activation without phosphorylation, 9-11 fold at 0.1 uM "
        "cGMP. Use tenfold dilute slope ratio with activated clearance "
        "matching PDE1A. Assume independent site pairs within dimers, "
        "1 T capture at unit ligand and 2 T residence, buffered water "
        "and metal. Omit phosphorylation and protect occupied enzyme."
    )
    basal: Stock = reads_amount(U)
    stimulated: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    gain = parameter(10, nonnegative=True)
    capture = cycle(rate=binding * basal * substrate,
                    per_cycle=[move(1, basal, stimulated), spend(1, substrate)])
    release = cycle(rate=off * stimulated,
                    per_cycle=[move(1, stimulated, basal), form(1, substrate)])
    hydrolyze = flow(source=substrate, target=product,
                     rate=activity * (basal + gain * stimulated) * substrate, publish_total=True)


free = cell.stock(cytosol, "pde5a_sites", U)
bound = cell.stock(cytosol, "pde5a_gaf_a_cgmp", U)
parts: tuple[Component, ...] = (
    GafActivation(basal=free, stimulated=bound, substrate=cgmp, product=gmp),
    Access(pool=free).named("pde5a_site_access"),
    synthesis(free, 0 * U / T, source="Optional mature sites. Total liver copies do not determine active sites."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime, longer than ligand residence."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
