"""Structural competition for core Mediator before Pol II recruitment.

R03 CPX-1969 distinguishes the cyclin C–CDK8 pair from assembled modules.
Chao et al., Mol Cell 2024, S1097276524007342 (human Mediator cryo-EM
and biochemistry), place MED12 and MED13 contacts on the core and
support repression of Pol II recruitment by the attached kinase module.
Model a preassembled MED12/13-containing module. No catalytic reaction
or inhibition by the isolated kinase dimer is assumed.

Track conserved assembly units over the short interval, neglecting turnover
of these structural pools. One module per core and a 2 T mean residence
borrow the scale of reader exchange, without assigning measured affinity.
The starting 0.5 U module pool can occupy at most half of 1 U core.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.nuclear_inventory import cell, nucleus


class MediatorPartition(Component):
    source = "CPX-1969 and Chao et al. 2024. Only free core assists loading."
    core: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    attach = cycle(
        rate=association * core * module,
        per_cycle=[spend(1, core), spend(1, module), form(1, complexed)],
    )
    detach = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, module), form(1, core)],
    )


class ModuleAccess(Component):
    source = (
        "Core Mediator attachment and NICD1 ternary recruitment (l04_nicd1_cdk8) "
        "both draw the free kinase module. Proportional grants under two pool "
        "turnovers per T, illustrative. It binds only when demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


core = cell.stock(nucleus, "free_core_mediator", U)
ckm = cell.stock(nucleus, "cdk8_kinase_module", U)
occupied = cell.stock(nucleus, "ckm_mediator", U)
start: dict[Stock, Quantity] = {core: 1 * U, ckm: 0.5 * U, occupied: 0 * U}
partition = MediatorPartition(core=core, module=ckm, complexed=occupied)
parts: tuple[Component, ...] = (partition, ModuleAccess(pool=ckm).named("cdk8_kinase_module_access"))
