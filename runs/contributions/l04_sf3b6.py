"""PMID 11500380. Human p14 contacts SF3B1 in SF3b and is
present in both U2 and U11/U12. For an optional assembly pulse,
supply a six-member SF3b missing only p14. Existing complete units
retain implicit p14. Let both sources compete between the DDX42
route and loading an otherwise ready U12 lacking RNPC3 and SF3b.
The order relative to RNPC3 and stable incorporation are assumptions.

Compare matched incomplete particles with and without p14. Count
one p14 per completed SF3b through both loading routes. At fixed
p14 vary U12 cores and follow DDX42 occupancy and minor A formation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_rnpc3 as minor, l04_sf3b1 as assembly
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


p14, incomplete, u12_core = (cell.stock(nucleus, name, U) for name in
                              ("free_sf3b6", "sf3b_without_p14", "u12_without_sf3b_rnpc3"))
# Borrow 1/(U T) effective capture from SF3B2/B4 incorporation for both steps.
parts: tuple[Component, ...] = (
    Access(pool=assembly.sf3b).named("sf3b_particle_access"),
    assembly.Sf3bCompletion(core=p14, cargo=incomplete,
                            product=assembly.sf3b).named("sf3b_p14_loading"),
    assembly.Sf3bCompletion(core=assembly.sf3b, cargo=u12_core,
                            product=minor.precursor).named("sf3b_u12_loading"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (p14, incomplete, u12_core)}
