"""At fixed phenylacetyl-CoA and glutamine, more GLYATL1 competes
with GLS and frees matrix CoA. Each conjugate retains both glutamine
nitrogens and the entire phenylacetyl group. Buffer protons and leave
downstream removal unresolved over this hepatic pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_gls import glutamine
from runs.contributions.l03_pdk4 import coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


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
# GLYATL1 (UniProt Q969I3, RHEA:18469) supplies the matrix pool read by GlutamineAcylation.
# Combine matrix entry and maturation into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "GLYATL1", active, 0 * U / T,
    source='Optional hepatic mitochondrial activity cohort.',
    route="matrix", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow illustrative matrix GLUD1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, donor: 0 * U, product: 0 * U}
start.update(expression_birth.start)
