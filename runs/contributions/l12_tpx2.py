"""PMID 23415226 supports TPX2 and augmin in branching nucleation in
Xenopus egg extracts. Transfer this dependency to a mitotic human
cohort as a hypothesis. Assume the branch-associated TPX2 fraction
is temporarily unavailable for the existing AURKA activation route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nme7 import RingActivation
from runs.contributions.l01_tacc3 import partner
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BranchSite(Component):
    source = (
        "One assembled augmin and one TPX2 per effective site. Assume "
        "rapid lattice sampling at half recruitment with 1 U polymer. "
        "Borrow 1 T unit encounter and 2 T residence from spindle AURKA. "
        "Treat a captured ring as stable to parent shrinkage until "
        "release. Borrow l01_nme7 binding and basal dimer growth per "
        "gamma with no NME7 gain. GTP buffered as in l05_brsk1."
    )
    factor: Stock = reads_amount(U)
    augmin: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    build = cycle(rate=association * factor * augmin * lattice / (1 * U + lattice),
                  per_cycle=[move(1, factor, site), spend(1, augmin)])
    detach = cycle(rate=off * site,
                   per_cycle=[move(1, site, factor), form(1, augmin)])


augmin = cell.stock(cytosol, "available_spindle_augmin", U)
site = cell.stock(cytosol, "lattice_tpx2_augmin", U)
branch = cell.stock(cytosol, "lattice_tpx2_augmin_gamma_ring", U)
parts: tuple[Component, ...] = (
    Access(pool=partner).named("spindle_tpx2_access"),
    Access(pool=augmin).named("spindle_augmin_access"),
    BranchSite(factor=partner, augmin=augmin, lattice=polymer, site=site),
    RingActivation(enzyme=site, gamma=gamma, occupied=branch, dimers=soluble,
                   lattice=polymer, gain=1).named("tpx2_branch_growth"),
)
# Vary augmin at matched spindle TPX2 and follow TACC3 phosphorylation.
# Count site and branch in both partners and 14 gamma per branch.
start: dict[Stock, Quantity] = {augmin: 0 * U, site: 0 * U, branch: 0 * U}
