"""Q04727 TCF antagonism and PMC6418302 HES1 interaction.
Assume a TLE4-competent context for the shared AXIN2 and HES1
promoters. Apply HES1 binding to the self-repressed dimer as for
TLE2, delaying its release. A TCF-associated TLE4 occupies a
different promoter and delays beta-catenin activation. Transfer
the effective TLE1 tetramer model (PMID 24596249). Supply a
closed full-length cohort outside the testis splice comparison.

Compare AXIN2 transcripts and AXIN available for APC at matched
TLE4 with varying HES1 occupancy. Each tetramer accounts for four
chains. Count one site in each bound state and two HES1 in the
feedback complex. Use the same assumed 1 T unit capture and 2 T
residence as TLE2 to isolate allocation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_tle1 import vacant
from runs.contributions.l07_tle2 import Tle2Assembly, Tle2Contact, blocked, RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


dimer, tetramer, hes, axin = states = tuple(cell.stock(nucleus, key, U) for key in (
    "tle4_dimer", "tle4_tetramer", "hes1_feedback_tle4", "axin2_tcf_tle4",
))
parts: tuple[Component, ...] = (
    Tle2Assembly(chain=dimer, pair=tetramer).named("tle4_assembly"),
    Tle2Contact(reader=tetramer, free=blocked, bound=hes).named("tle4_hes1"),
    Tle2Contact(reader=tetramer, free=vacant, bound=axin).named("tle4_axin2"),
    RemodelerAccess(pool=tetramer).named("tle4_tetramer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
