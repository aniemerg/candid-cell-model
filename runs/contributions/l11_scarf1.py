"""Competing scavenger sites feed one lysosomal LIPA substrate pool.

R-HSA-2197645. PMID 22279061 describes oxidized LDL uptake and
glycosylation-dependent SCARF1 function. PMID 15145948 examines joint
SR-A and SREC-I contributions with acetylated LDL in mouse macrophages.
Assume coexpression for this human oxidized LDL tracer and a stable,
fully processed SCARF1 pulse. Borrow MSR1's synthetic binding, release
and recycling times to isolate abundance effects. Vary surface SCARF1
at equal particle and MSR1 pulses, comparing MSR1 uptake and lysosomal
sterol export. Add bound once to SCARF1 and tracer totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l11_msr1 import Scavenging, particle, ester
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScavengerAccess(Component):
    source = "Assume two receptor cohorts can each request one free tracer pool per T."
    particle: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(particle, capacity=ceiling * particle, grant=proportional)


receptor = cell.stock(cytosol, "surface_scarf1", U)
bound = cell.stock(cytosol, "scarf1_oxldl", U)
access = ScavengerAccess(particle=particle)
capture = Scavenging(particle=particle, receptor=receptor, bound=bound, ester=ester).named("scarf1_oxldl_capture")
# l01_calr_scarf1 takes the same receptor for calreticulin uptake.
parts: tuple[Component, ...] = (
    access, capture, Access(pool=receptor).named("surface_scarf1_access"),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, bound: 0 * U}
