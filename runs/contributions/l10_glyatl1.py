"""At fixed phenylacetyl-CoA and glutamine, more GLYATL1 competes
with GLS and frees matrix CoA. Each conjugate retains both glutamine
nitrogens and the entire phenylacetyl group. Buffer protons and leave
downstream removal unresolved over this hepatic pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_gls import glutamine
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamineAcylation(Component):
    source = (
        "Q969I3 RHEA:18469. Human GLYATL1 substrate pair PMID 22475485. "
        "Assign matrix access conditionally from human liver mitochondrial "
        "activity PMID 7983681, which did not assign the gene. Use 1/T "
        "at unit stocks in the dilute limit. No hours/T conversion for "
        "hepatocyte half-lives (PMID 29449567)."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, free), move(1, acceptor, product)],
                     publish_extent=True)


active = cell.stock(matrix, "active_glyatl1", U)
donor = cell.stock(matrix, "phenylacetyl_coa", U)
product = cell.stock(matrix, "phenylacetylglutamine", U)
route = GlutamineAcylation(enzyme=active, donor=donor, acceptor=glutamine, product=product, free=coa)
parts: tuple[Component, ...] = (
    route,
    # The thioester is now also spent by the glycine transfer of
    # l06b_phenylacetylglycine, R-HSA-9971063, the family's other acceptor
    # on this same substrate. That transfer and the glutamine one above
    # both draw on this pool, so it needs one shared ceiling, declared
    # with the stock. No import of that module is added here.
    Access(pool=donor).named("matrix_phenylacetyl_coa_access"),
    synthesis(active, 0 * U / T, source="Optional hepatic mitochondrial activity cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative matrix GLUD1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, donor: 0 * U, product: 0 * U}
