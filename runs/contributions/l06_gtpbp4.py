"""Follow a pre-60S cohort with both eL31 and uL15 explicitly tracked.

For the joint comparison supply both nuclear proteins and set the
single-protein paths l05_rpl31.supply.assembly and l06_rpl27a.assembly.
incorporation to zero. Otherwise their implicit partner supplies compete
with the joint cohort for the same large rRNA sets. Compare slower factor
release at fixed recruitment and follow l05_processome.supply.reserve.
Each joint assembly retains one rRNA set and one of each protein through
the unbound, occupied and released states.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l05_processome as ss, l05_rpl31, l06_rpl27a, l10_cyclase
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class JointPre60S(Component):
    source = (
        "Use the same stoichiometry as l05_rpl31 and l06_rpl27a. Assume "
        "a joint assembly rate of 1/T per rRNA set at 1 U each protein. "
        "Synthetic 3/T mobilization limits share competing assembly "
        "requests proportionally. 5S and other partners are implicit."
    )
    rrna: Stock = reads_amount(U)
    el31: Stock = reads_amount(U)
    ul15: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    rna_access = share(rrna, capacity=ceiling * rrna, grant=proportional)
    el31_access = share(el31, capacity=ceiling * el31, grant=proportional)
    ul15_access = share(ul15, capacity=ceiling * ul15, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(
        rate=association * rrna * el31 * ul15,
        per_cycle=[spend(1, rrna), spend(1, el31), spend(1, ul15), form(1, particle)],
        publish_extent=True,
    )


class GTPBP4Recycling(Component):
    source = (
        "Q9BZE4 rows 666672 and 666680 (IDA). Human HEK293 pre-60S "
        "structures doi:10.1038/s41467-020-17237-x resolve GTPBP4 "
        "contacts and release around export. Pool export, release and "
        "return. Assume one GTP hydrolyzed per completed cycle, rapid "
        "nuclear exchange with the cytosolic nucleotide pool and implicit "
        "phosphate. Timing of hydrolysis is unresolved. Assume 1/T "
        "recruitment at 0.25 U factor and 1/T release at 1 U GTP. "
        "Only unbound protein retires, sharing its budget with binding."
    )
    active: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    ceiling = parameter(5 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    binding = parameter(4 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(
        rate=binding * particle * active,
        per_cycle=[spend(1, particle), spend(1, active), form(1, bound)],
        publish_extent=True,
    )
    finish = cycle(
        rate=release * bound * gtp,
        per_cycle=[spend(1, bound), spend(1, gtp), form(1, gdp), form(1, active), form(1, spare)],
        publish_extent=True,
    )


particle = cell.stock(nucleus, "joint_el31_ul15_pre60s", U)
active = cell.stock(nucleus, "available_gtpbp4", U)
bound = cell.stock(nucleus, "pre60s_with_gtpbp4", U)
assembly = JointPre60S(
    rrna=ss.remainder, el31=l05_rpl31.imported, ul15=l06_rpl27a.nuclear, particle=particle,
)
recycling = GTPBP4Recycling(
    active=active, particle=particle, bound=bound, gtp=l10_cyclase.gtp,
    gdp=l10_cyclase.gdp, spare=ss.spare,
)
supply = synthesis(active, 0.025 * U / T, source="Assume balanced input at 0.25 U free factor.")
loss = degradation(active, 0.1 / T, source="Borrow the illustrative nuclear ERI1 lifetime.")
parts: tuple[Component, ...] = (assembly, recycling, supply, loss)
start: dict[Stock, Quantity] = {particle: 0 * U, active: 0.25 * U, bound: 0 * U}
