"""CPX-2694, PMID 32029631. Restrict to the full human HCC
cohort for H2A. Select one SYMPK and one CSTF2 with the existing
zinc-loaded CPSF73:CPSF100 unit. This composition does not establish
absolute CSTF2 dependence for all histones. Assume rapid CSTF2
nuclear entry with assembly and return on dissociation. Compare
CSTF2 at matched H2A and FOS for U7 cleavage versus CPA assembly.
Count one HCC in each engaged U7 cleavage complex until cut. H4
retains its separate simplified use of the free nuclease module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_core_cpa as cpa, l04_cstf as cstf
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HistoneCleavageAssembly(Component):
    source = "Borrow CPSF 1 T assembly at unit partners and 2 T residence for unengaged complexes."
    cleavage: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=capture * cleavage * scaffold * binder,
                     per_cycle=[move(1, cleavage, active), spend(1, scaffold), spend(1, binder)])
    split = cycle(rate=off * active,
                  per_cycle=[move(1, active, cleavage), form(1, scaffold), form(1, binder)])


active = cell.stock(nucleus, "histone_cleavage_core", U)
parts: tuple[Component, ...] = (
    Access(pool=cpa.scaffold).named("free_sympk_access"),
    Access(pool=cstf.two).named("free_cstf2_access"),
    Access(pool=active).named("histone_core_access"),
    HistoneCleavageAssembly(cleavage=cpa.factors.enzyme, scaffold=cpa.scaffold,
                            binder=cstf.two, active=active),
)
start: dict[Stock, Quantity] = {active: 0 * U}
