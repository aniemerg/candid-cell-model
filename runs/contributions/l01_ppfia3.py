"""PMC6954185, LAR D1/D2 and liprin-alpha3 SAM structure and
cellular clustering assays. Test the limiting case of reciprocal
D1 occlusion on dimerization. In a coexpressing surface pulse
vary PPFIA3 and follow liganded INSR phosphorylation and free LAR
for TRIO. Substrate choice follows l02_ptprf and is extrapolated.
Each cluster retains two LAR chains and two liprin equivalents.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_ptprf import lar
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LarCluster(Component):
    source = (
        "Supply preassociated full-length liprin-alpha3 dimers. "
        "Approximate higher-order clusters by one pair of D1 "
        "contacts per scaffold dimer. Assume cooperative capture "
        "of two LAR at unit chains in 1 T and 2 T residence. "
        "Restrict turnover and TRIO recruitment to free receptors."
    )
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=capture * scaffold * enzyme * enzyme,
                     per_cycle=[spend(1, scaffold), spend(2, enzyme), form(1, cluster)],
                     publish_extent=True)
    release = cycle(rate=off * cluster,
                    per_cycle=[spend(1, cluster), form(1, scaffold), form(2, enzyme)])


dimer = cell.stock(cytosol, "ppfia3_dimer", U)
cluster = cell.stock(cytosol, "ppfia3_dimer_two_ptprf", U)
parts: tuple[Component, ...] = (
    LarCluster(scaffold=dimer, enzyme=lar, cluster=cluster),
    Access(pool=lar).named("ptprf_surface_access"),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, cluster: 0 * U}
