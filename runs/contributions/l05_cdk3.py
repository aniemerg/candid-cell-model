"""Q00526 PMID 15084261. For an optional G0/G1 pulse count one
non-CDK8 cyclin C per CDK3 and one representative S807/S811 mark
per available RB1. Assume delayed rebinding until CTDSPL reset.
Keep this cohort separate from FOXM1c-derived RB and avoid assigning
E2F release to a single mark. Compare free RB1 and its availability
to other factors at matched CTDSPL. Borrow cyclin E1 association,
2 T residence and CDK4 unit turnover. Buffer proton and water and
assume fast nuclear nucleotide exchange."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import move
from runs.protein_turnover import synthesis, degradation
from runs.contributions.l06_ctdspl import RbReturn, active as phosphatase, rb1, phosphate_c
from runs.contributions.l04_cdk2 import CyclinBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c


class EarlyRbMark(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    rb: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylate = cycle(rate=activity * pair * rb * atp,
                          per_cycle=[move(1, rb, marked), move(1, atp, adp)],
                          publish_extent=True)


kinase = cell.stock(nucleus, "free_cdk3", U)
cyclin = cell.stock(nucleus, "free_cyclin_c", U)
pair = cell.stock(nucleus, "cyclin_c_cdk3", U)
marked = cell.stock(nucleus, "cdk3_monophosphorylated_rb1", U)
reaction = EarlyRbMark(
    kinase=kinase,
    cyclin=cyclin,
    pair=pair,
    marked=marked,
    rb=rb1,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, 
    CyclinBinding(kinase=kinase, cyclin=cyclin, active=pair).named("cyclin_c_cdk3_binding"),
    RbReturn(enzyme=phosphatase, substrate=marked, available=rb1,
             pi=phosphate_c).named("cdk3_rb_reset"),
    *(rule for partner in (kinase, cyclin) for rule in (
        synthesis(partner, 0 * U / T, source="Conditional G0 pulse."),
        degradation(partner, 0.1 / T, source="Borrow free CDK2 lifetime."),
    )),
    Access(pool=kinase).named("cdk3_access"),
    Access(pool=cyclin).named("free_cyclin_c_access"),
)
start: dict[Stock, Quantity] = {
    kinase: 0 * U,
    cyclin: 0 * U,
    pair: 0 * U,
    marked: 0 * U,
}
