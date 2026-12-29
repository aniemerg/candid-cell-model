"""Q9Y5P8 GO:0000159 and GO:0019888. PR70 association with pRb
and calcium-dependent dephosphorylation in cells (PMID 17991896)
motivate an optional pulse of calcium-competent nuclear PR70.
Count one regulatory unit per PP2A AC core, competing with B56alpha.
Reconstitute the catalytic pool from existing core and supplied PR70,
and recycle both by dissociation. No extra source of active enzyme.

Reverse the final effective phosphorylation in l04_cdk2. Assume this
is sufficient to restore E2F binding, with one phosphate returned to
the exchangeable cytosolic pool. Assume 1 T association and catalysis
at unit amounts, matching CDK2, with a twofold longer residence."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l09_b56a import core
from runs.contributions.l04_cdk2 import inactive_rb
from runs.contributions.l07_e2f import rb1
from runs.contributions.l10_nak import phosphate_c


class PR70Targeting(Component):
    source = __doc__
    pr70: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * core * pr70,
        per_cycle=[spend(1, core), spend(1, pr70), form(1, active)],
    )
    separate = cycle(
        rate=dissociation * active,
        per_cycle=[spend(1, active), form(1, core), form(1, pr70)],
    )
    recover = cycle(
        rate=activity * active * refractory,
        per_cycle=[spend(1, refractory), form(1, available), form(1, phosphate)],
        publish_extent=True,
    )


pr70 = cell.stock(nucleus, "ca_competent_pr70", U)
active = cell.stock(nucleus, "active_pp2a_pr70", U)
reaction = PR70Targeting(
    pr70=pr70,
    active=active,
    core=core,
    refractory=inactive_rb,
    available=rb1,
    phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    pr70: 0 * U,
    active: 0 * U,
}
