"""USP37 strips the chain off tagged cyclin A2 and gives the cyclin back.

R-HSA-5697009 (Reactome release 99, Ub-specific processing proteases):
USP37 with RUVBL1 and PSMC5 deubiquitinates CCNA1 and CCNA2, citing PMID
21596315 (Huang et al. 2011, Mol Cell), where USP37 is induced at G1/S,
binds and deubiquitinates cyclin A and so promotes S-phase entry, with
APC/C-CDH1 opposing it.

l09_ccna2 builds the APC/C chains on cyclin A2-CDK1, releases the tagged
cyclin and sends it to the proteasome, with no way back. Add the reverse:
a USP37 cohort takes the tagged cyclin, cleaves the chain en bloc and
returns the cyclin to the CDK1-pairing pool of l01_fmnl2 while the
ubiquitin goes to the free pool of l09_uba6.

So the tagged cyclin now has two fates and USP37 competes with proteasome
delivery for it, which is the opposition the paper describes. The cohort
is optional and starts at zero, so the default cell is unchanged. Compare
recovered cyclin A2 and peptide output across USP37 inputs.

RUVBL1 and PSMC5 are named in the Reactome complex and have no stocks, so
one unit here means one competent USP37 assembly and their contribution is
unresolved rather than absent. Whether the cyclin needs its CDK1 for the
contact is not resolved; the tagged stock carries none, as l09_ccna2 sets
it. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_fmnl2 import cyclin
from runs.contributions.l09_ccna2 import tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CyclinRescue(Component):
    source = (
        "R-HSA-5697009 and PMID 21596315 for the enzyme, the substrate and "
        "the direction, with no rate reported. Borrow the 1/(U T) capture "
        "and 2 T residence of the other deubiquitinase contacts in this "
        "cell and its 1 T cleavage, so a bound chain is cut on the same "
        "scale as the 0.5/(U T) proteasome encounter it competes with. "
        "The four ubiquitins of the l09_ccna2 chain return together, which "
        "is the en bloc case; a processive trim is not resolved."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * client,
                 per_cycle=[move(1, client, bound), spend(1, enzyme)], publish_extent=True)
    let_go = cycle(rate=off * bound, per_cycle=[move(1, bound, client), form(1, enzyme)])
    strip = cycle(rate=cleavage * bound,
                  per_cycle=[spend(1, bound), form(1, enzyme), form(1, cyclin), form(4, ub)],
                  publish_extent=True)


enzyme = cell.stock(cytosol, "competent_usp37", U)
bound = cell.stock(cytosol, "usp37_tagged_ccna2", U)
# The tagged cyclin keeps its declaration, start and policy in l09_ccna2 and
# the free cyclin pool its own in l01_fmnl2.
parts: tuple[Component, ...] = (
    CyclinRescue(enzyme=enzyme, client=tagged, bound=bound, cyclin=cyclin,
                 ub=ubiquitin).named("l09_usp37_rescues_ccna2"),
    Access(pool=enzyme).named("l09_competent_usp37_access"),
    Access(pool=bound).named("l09_usp37_ccna2_access"),
    synthesis(enzyme, 0 * U / T, source="Optional G1/S USP37 cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow the 10 T free deubiquitinase lifetime of this cell."),
)
# Each bound unit counts one cyclin with its four ubiquitins and one USP37.
start: dict[Stock, Quantity] = {enzyme: 0 * U, bound: 0 * U}
