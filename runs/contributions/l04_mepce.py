"""An optional methyltriphosphate-capped 7SK cohort limits pause release.

Q7L2J0 RHEA:58780 and PMID 30559425 support gamma-phosphate
methylation on 7SK. Human cell data (PMC2811026) distinguish cap
formation from the structural contribution of retained MePCE. Follow
only the newly capped route. No requirement that all stable particles
be methylated. Resolve HEXIM dimers. Retain one MePCE
on each new particle. Ignore replacement on the short timescale.

HeLa sequestration data (doi:10.1038/35104581) motivate reversible
P-TEFb recruitment. Assume one tracked CDK9:cyclin T2b per occupied
particle. Other isoforms and additional contacts are unresolved. At
matched 7SK precursor input compare 0.1 vs 1 U active MePCE. Follow
free T2b kinase, Pol II pause release and SAM use. Capped intermediates plus free and occupied
core counts methyl transfers. Only free enzyme turns over. Include
occupied particles in the 0.1 U T2b balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l07_cdk9 import active_t2b
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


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
    # Q4G0J3, PMID 23471002. Human in vivo RNA binding data
    # require LARP7 on 7SK before P-TEFb recruitment. Assume
    # stable incorporation after capping at the kinase encounter
    # rate. Count one LARP7 per core including after WDR43 release.
    # Compare unoccupied capped RNA and free kinase at substoichiometric
    # and matched LARP7 relative to incoming 7SK.
    capped: Stock = reads_amount(U)
    larp7: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    # PMID 15713661 and 15713662, human oligomerization and
    # kinase assays. Treat stable oligomers as dimers. Optional
    # HEXIM2 homodimers complement preformed HEXIM1 dimers.
    # Ignore mixed dimers and retain identity only in aggregate:
    # two monomers per free dimer, licensed or occupied core.
    # Assume rapid stable dimerization (1 T at 1 U monomer)
    # and a 2 T residence on kinase-free 7SK. Compare free
    # active T2b as HEXIM2 varies at limiting HEXIM1 supply.
    two: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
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
        per_cycle=[spend(1, enzyme), spend(1, precursor), move(1, donor, spent), form(1, capped)],
        publish_extent=True,
    )
    stabilize = cycle(rate=loading * capped * larp7,
                      per_cycle=[move(1, capped, scaffold), spend(1, larp7)])
    dimerize = cycle(rate=pairing * two * two,
                     per_cycle=[spend(2, two), form(1, dimers)])
    license = cycle(rate=capture * scaffold * dimers,
                    per_cycle=[move(1, scaffold, core), spend(1, dimers)])
    unload = cycle(rate=release * core,
                   per_cycle=[move(1, core, scaffold), form(1, dimers)])
    bind = cycle(rate=capture * core * kinase,
                 per_cycle=[spend(1, core), spend(1, kinase), form(1, occupied)])
    unbind = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, core), form(1, kinase)])


two = cell.stock(nucleus, "free_hexim2", U)
dimers = cell.stock(nucleus, "available_hexim_dimers", U)
scaffold = cell.stock(nucleus, "larp7_mepce_7sk_before_hexim", U)
larp7 = cell.stock(nucleus, "available_larp7", U)
capped = cell.stock(nucleus, "mepce_7sk_before_larp7", U)
active = cell.stock(nucleus, "active_mepce", U)
precursor = cell.stock(nucleus, "triphosphate_7sk", U)
core = cell.stock(nucleus, "mepce_capped_7sk", U)
occupied = cell.stock(nucleus, "mepce_7sk_sequestered_cdk9_t2b", U)
route = SevenSkAssembly(two=two, dimers=dimers, scaffold=scaffold,
                        larp7=larp7, capped=capped, enzyme=active, precursor=precursor, donor=sam, spent=sah,
                        core=core, kinase=active_t2b, occupied=occupied)
# MEPCE (UniProt Q7L2J0, RHEA:58780) supplies the nucleus pool read by SevenSkAssembly.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "MEPCE", active, 0.1 * U / T,
    source='Effective nuclear supply of active free MePCE.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    Access(pool=core).named("hexim_core_access"),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow RNMT 10 T turnover for unbound enzyme."),
)
start: dict[Stock, Quantity] = {larp7: 1 * U, capped: 0 * U, active: 1 * U, precursor: 0 * U, core: 0 * U, occupied: 0 * U}


start.update({two: 0 * U, dimers: 1 * U, scaffold: 0 * U})
start.update(expression_birth.start)
