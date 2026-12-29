"""Assemble cyclin E1-CDK2 and expose E2F activity to CDC6 transcription.

CPX-2015 lists one each P24864 and P24941. Human cell-cycle analysis
(PMC4076869) motivates a late-G1 transition to inactive hyperphosphorylated
RB. Track the final effective phosphorylation on a primed masked pool
(one ATP consumed, earlier modifications implicit). Basal dissociation
remains reversible. Refractory RB stays unavailable over this short run.
Assume fast access to cytosolic nucleotides and activation upon assembly.

Use an illustrative pulse of cyclin E1, comparable with available CDK2.
Free kinase replacement takes 10 T, slower than assumed 1 T association
at unit partner abundance. Preserve exchangeable CDK2 for other cyclins.
The optional E2F3 cohort still determines whether substrate is present.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l07_e2f as e, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CyclinBinding(Component):
    source = "CPX-2015. One competent kinase per bound cyclin."
    kinase: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * kinase * cyclin,
        per_cycle=[spend(1, kinase), spend(1, cyclin), form(1, active)],
    )
    separate = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, kinase), form(1, cyclin)],
    )


class KinaseAccess(Component):
    source = "Assume up to two free pools per T across partners and turnover."
    kinase: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)


class RBRelease(Component):
    source = "CPX-2015. At unit enzyme and ATP assume twice the baseline unmasking hazard."
    enzyme: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(masked, capacity=ceiling * masked, grant=proportional)
    phosphorylate = cycle(
        rate=activity * enzyme * atp * masked,
        per_cycle=[
            spend(1, masked), spend(1, atp), form(1, exposed), form(1, refractory), form(1, adp),
        ],
        publish_extent=True,
    )


cdk2 = cell.stock(nucleus, "free_cdk2", U)
e1 = cell.stock(nucleus, "free_cyclin_e1", U)
active = cell.stock(nucleus, "cyclin_e1_cdk2", U)
inactive_rb = cell.stock(nucleus, "phosphorylated_refractory_rb1", U)
assembly = CyclinBinding(kinase=cdk2, cyclin=e1, active=active).named("cyclin_e1_binding")
release = RBRelease(
    enzyme=active, masked=e.masked, exposed=e.active, refractory=inactive_rb,
    atp=energy.atp_c, adp=energy.adp_c,
)
parts: tuple[Component, ...] = (
    assembly, release, KinaseAccess(kinase=cdk2),
    synthesis(cdk2, 0.05 * U / T, source="Effective nuclear CDK2 delivery."),
    degradation(cdk2, 0.1 / T, source="First-order turnover of unbound kinase."),
)
start: dict[Stock, Quantity] = {cdk2: 0.5 * U, e1: 0.5 * U, active: 0 * U, inactive_rb: 0 * U}
