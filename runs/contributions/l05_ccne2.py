"""PMID 9858585 establishes human cyclin E2 binding to CDK2.
PMID 10202152 identifies cyclin E-CDK2 as a Ser484 UBF kinase but
does not resolve E2 specificity. Use the existing E1 complex as the
representative kinase. Model only the competition effect of a finite
E2 cohort. E2-bound CDK2 remains intact and can dissociate. Its
activity toward UBTF remains unknown. Compare with E2 absent.

Borrow E1 association and release rates for E2 and the CDK4 rate
for UBF activation. Both kinase classes compete for the same
prepared promoter with an assumed 2/T encounter ceiling. This does
not predict the sign of E2 regulation in vivo.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l04_cdk2 import CyclinBinding, cdk2, active
from runs.contributions.l05_ubtf import G1TemplateActivation, pending
from runs.contributions.l07_sl1 import sl1_ready
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class UBTFAllocation(Component):
    source = __doc__
    pool: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)


e2 = cell.stock(nucleus, "free_cyclin_e2", U)
bound = cell.stock(nucleus, "cyclin_e2_cdk2", U)
parts: tuple[Component, ...] = (
    CyclinBinding(kinase=cdk2, cyclin=e2, active=bound).named("cyclin_e2_binding"),
    UBTFAllocation(pool=pending),
    G1TemplateActivation(active=active, pending=pending, ready=sl1_ready,
                         atp=atp_c, adp=adp_c).named("cdk2_ubtf_activation"),
)
start: dict[Stock, Quantity] = {e2: 0 * U, bound: 0 * U}
