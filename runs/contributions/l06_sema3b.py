"""A post-crossing commissural neuron hypothesis, absent at baseline.

Supply a SEMA3B pulse and NRP2 sites, then vary surface Plexin-A1 at
equal NADPH and filament inputs. Count oxidized ACTB separately from
reusable monomer. Follow the resulting filament supply to Arp2/3.
This tests a possible coupling and does not infer axon trajectory.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SemaphorinRecruitment(Component):
    source = (
        "Q13214 row 396997 (TAS). PMC2816738 vertebrate commissural "
        "neurons motivate NRP2 and stage-dependent Plexin-A1. Assume "
        "one effective ligand and each coreceptor per signaling site. "
        "Borrow MICAL1 recruitment from SEMA3A/NRP1/Plexin-A1 cell "
        "experiments PMC2846290 as a hypothesis for SEMA3B. Closed "
        "protein cohorts over a short pulse. Assume committed binding "
        "and 1 T recruitment at unit inputs, reversible MICAL1 occupancy."
    )
    ligand: Stock = reads_amount(U)
    nrp2: Stock = reads_amount(U)
    plexin: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * nrp2 * plexin,
                 per_cycle=[spend(1, ligand), spend(1, nrp2), spend(1, plexin), form(1, site)])
    recruit = cycle(rate=recruitment * site * free,
                    per_cycle=[spend(1, site), spend(1, free), form(1, active)])
    detach = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, site), form(1, free)])


class ActinOxidation(Component):
    source = (
        "Q8TDZ2, PMID 29343822. Count one representative methionine "
        "oxidation per released subunit. Assume available oxygen, bound "
        "flavin and negligible repair. Synthetic 0.5/T fractional loss "
        "at unit inputs, comparable to basal turnover."
    )
    enzyme: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * polymer * donor,
        per_cycle=[move(1, polymer, modified), move(1, donor, spent)],
        publish_extent=True,
    )


ligand = cell.stock(cytosol, "sema3b_outside", U)
nrp2 = cell.stock(cytosol, "surface_nrp2", U)
plexin = cell.stock(cytosol, "surface_plxna1", U)
site = cell.stock(cytosol, "liganded_nrp2_plxna1", U)
free = cell.stock(cytosol, "available_mical1", U)
active = cell.stock(cytosol, "plexin_active_mical1", U)
oxidized = cell.stock(cytosol, "mical_oxidized_actb", U)
assembly = SemaphorinRecruitment(ligand=ligand, nrp2=nrp2, plexin=plexin, site=site, free=free, active=active)
turnover = ActinOxidation(enzyme=active, polymer=filament, modified=oxidized, donor=nadph, spent=nadp)
# Owner policy for surface NRP2, which the PLXNA3 SEMA3F route (l06_plxna3) also takes.
parts: tuple[Component, ...] = (
    assembly, turnover,
    Access(pool=nrp2).named("surface_nrp2_access"),
    # The plexin-A4 arm of l02_sema3b_plxna4 spends the same ligand
    # and MICAL1 pools, so each gets its one policy here.
    Access(pool=ligand).named("sema3b_outside_access"),
    Access(pool=free).named("available_mical1_access"),
)
start: dict[Stock, Quantity] = {
    ligand: 0 * U, nrp2: 0 * U, plexin: 0 * U, site: 0 * U,
    free: 0.5 * U, active: 0 * U, oxidized: 0 * U,
}
