"""PMIDs 9723183 and 10051099 mouse spermatocytes support HSP70-2
association with Cdc2 and acquisition of cyclin B1 binding competence.
Transfer only this maturation step to an optional human spermatocyte
pulse. Interpret existing cytosolic l06_ireb2 CDK1 as competent
monomer. Keep ordinary somatic supply separate and unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ireb2 import cdk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Cdk1Maturation(Component):
    source = (
        "Assume one HSPA2 per productive encounter and one effective "
        "ATP hydrolysis, with cochaperones buffered. Unit-input 1 T "
        "capture and 1 T residence as for cyclin pairing. Pool nucleotide "
        "exchange with release. No direct CDK1 phosphorylation."
    )
    helper: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    exit_rate = parameter(1 / T, nonnegative=True)
    trap = cycle(rate=encounter * helper * client * atp,
                 per_cycle=[move(1, client, held), spend(1, helper), spend(1, atp), form(1, pi)])
    release = cycle(rate=exit_rate * held,
                    per_cycle=[move(1, held, ready), form(1, helper), form(1, adp)],
                    publish_extent=True)


helper, client, held = states = tuple(cell.stock(cytosol, label, U) for label in (
    "available_hspa2", "cdk1_before_cyclin_competence", "hspa2_adp_cdk1",
))
parts: tuple[Component, ...] = (
    Cdk1Maturation(helper=helper, client=client, held=held, ready=cdk,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=helper).named("hspa2_free_access"),
    synthesis(helper, 0 * U / T, source="Conditional HSPA2 delivery."),
    degradation(helper, 0.05 / T, source="Borrow free CMA HSPA8 lifetime."),
)
# Replace a competent CDK1 pulse with the same client input and
# compare cyclin B1 assembly. Held counts one client, HSPA2 and ADP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
