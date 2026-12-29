"""An optional methyltriphosphate-capped 7SK cohort limits pause release.

Q7L2J0 RHEA:58780 and PMID 30559425 support gamma-phosphate
methylation on 7SK. Human cell data (PMC2811026) distinguish cap
formation from the structural contribution of retained MePCE. Follow
only the newly capped route. No requirement that all stable particles
be methylated. Treat LARP7 and HEXIM as permissive. Retain one MePCE
on each new particle. Ignore replacement on the short timescale.

HeLa sequestration data (doi:10.1038/35104581) motivate reversible
P-TEFb recruitment. Assume one tracked CDK9:cyclin T2b per occupied
particle. Other isoforms and additional contacts are unresolved. At
matched 7SK precursor input compare 0.1 vs 1 U active MePCE. Follow
free T2b kinase, Pol II pause release and SAM use. Free plus occupied
core counts methyl transfers. Only free enzyme turns over. Include
occupied particles in the 0.1 U T2b balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_cdk9 import active_t2b
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SevenSkAssembly(Component):
    source = (
        "Q7L2J0. Borrow 1/T transfer at unit enzyme and 4 U SAM from "
        "PRMT5, a 2/T access limit, 1/T capture at 1 U core and a "
        "2 T residence matching the productive Pol II interval."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    cap = cycle(
        rate=activity * enzyme * donor * precursor,
        per_cycle=[spend(1, enzyme), spend(1, precursor), move(1, donor, spent), form(1, core)],
        publish_extent=True,
    )
    bind = cycle(rate=capture * core * kinase,
                 per_cycle=[spend(1, core), spend(1, kinase), form(1, occupied)])
    unbind = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, core), form(1, kinase)])


active = cell.stock(nucleus, "active_mepce", U)
precursor = cell.stock(nucleus, "triphosphate_7sk", U)
core = cell.stock(nucleus, "mepce_capped_7sk", U)
occupied = cell.stock(nucleus, "mepce_7sk_sequestered_cdk9_t2b", U)
route = SevenSkAssembly(enzyme=active, precursor=precursor, donor=sam, spent=sah,
                        core=core, kinase=active_t2b, occupied=occupied)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective nuclear supply of active free MePCE."),
    degradation(active, 0.1 / T, source="Borrow RNMT 10 T turnover for unbound enzyme."),
)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, core: 0 * U, occupied: 0 * U}
