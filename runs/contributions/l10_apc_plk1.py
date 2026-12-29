"""R-HSA-174119. PLK1 can mark the free APC/C first, without CDK1.

The partner of R-HSA-174132. Reactome gives the two kinases the same
input and the same output entity in separate reactions, so neither
primes the other: PLK1 can act on the unphosphorylated complex directly.
l10_apc_tpr wrote CDK1 first and PLK1 second and recorded the order as
an assumption; this is the other order, and together they make the two
marks random rather than sequential.

The molecular forms: the free complex can go to a PLK1-marked form or to
a CDK1-marked form, and both converge on the doubly marked complex that
l09_anapc1 licenses at the APC1 loop before CDC20 binds in l09_cdc27.
What that changes downstream is which kinase is rate limiting. With a
strict order, losing either kinase stops the chain at the same place;
with both routes open, losing one leaves the other able to carry the
complex all the way, and the free complex is now contested by two
first-mark routes, which share it through the policy in l10_apc_tpr.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l06_ireb2 import pair as cdk1
from runs.contributions.l09_anapc1 import primed
from runs.contributions.l10_apc_tpr import bare
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PloMarkedRoute(Component):
    source = (
        "Measured: Reactome R-HSA-174119, 'Free APC/C phosphorylated by "
        "Plk1', with p-T210-PLK1 as catalyst and the same unphosphorylated "
        "APC/C input and phosphorylated output as R-HSA-174132, which "
        "names CCNB1:p-T161-CDK1 instead. That the two reactions share "
        "input and output is the evidence that the marks are not ordered. "
        "Golan et al. 2002 J Biol Chem 277:15552 (PMID 11859075) report "
        "joint activation by CDK1-cyclin B and Plk, and Kraft et al. 2003 "
        "EMBO J 22:6598 (PMID 14657031) the mitotic phosphorylation of the "
        "human APC/C; Reactome records that the essential sites and the "
        "responsible kinases are not known with certainty. "
        "Borrowed: everything else from l10_apc_tpr, which owns the free "
        "complex and its optional supply, and whose two coefficients, "
        "one-ATP-per-mark form and retained phosphates this route repeats "
        "so that the two orders are directly comparable. The kinases are "
        "the same pools, the optional PLK1 cohort of l01_gravin and the "
        "active cyclin B1-CDK1 of l06_ireb2. "
        "Assumed: that the two orders proceed at the same rates, there "
        "being no measured difference to transfer, so the split between "
        "them in any run follows the two kinase amounts alone. As in "
        "l10_apc_tpr one effective mark stands for the whole TPR group, two "
        "phosphates stay on the complex and no reversal is written. Both "
        "kinases are retained."
    )
    polo: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(
        rate=assisted * polo * bare * atp,
        per_cycle=[move(1, bare, marked), move(1, atp, adp)], publish_extent=True,
    )
    second = cycle(
        rate=transfer * kinase * marked * atp,
        per_cycle=[move(1, marked, licensed), move(1, atp, adp)], publish_extent=True,
    )


marked = cell.stock(cytosol, "apc_c_plk1_marked", U)
# The one new state has a single draw, the CDK1 mark below it. The free
# complex is now drawn by this route and by the CDK1-first route, so its one
# policy is with its owner l10_apc_tpr. The primed pool both orders fill still
# has one draw of its own, the APC1 licensing in l09_anapc1.
parts: tuple[Component, ...] = (
    PloMarkedRoute(polo=plk1, kinase=cdk1, bare=bare, marked=marked, licensed=primed,
                   atp=atp_c, adp=adp_c).named("l10_apc_plk1_first_route"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
