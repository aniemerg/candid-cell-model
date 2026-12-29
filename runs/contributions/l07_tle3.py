"""Q04726. PMID 21459326 Fig. 6C reports reduced Axin2 and Nkd2
responses in undifferentiated 3T3-L1 cells. Select the TCF-associated
repression arm of TLE3 in a permissive preadipocyte, distinct from
PPARgamma coactivation. Assume a nuclear TLE3 binding unit occupies
one resident TCF footprint and excludes productive beta-catenin
recruitment. Do not infer measured TLE3 occupancy at either locus.

At fixed nuclear beta-catenin vary the competent TLE3 pool. Compare
translated Axin available for APC and NKD2 available to escort cargo.
TLE1 and TLE3 share AXIN2 slots. Count each blocked state toward
the corresponding promoter and the closed TLE3 cohort. No new
transcriptional weight and no added beta-catenin degradation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_axin2 import vacant as axin
from runs.contributions.l07_chd8 import vacant as nkd
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class TleThreeContact(NucleosomeContact):
    source = "Match TLE1 1/(U T) contact and 2 T residence at both TCF sites."


factor, axin_bound, nkd_bound = (
    cell.stock(nucleus, key, U) for key in ("tle3_units", "axin2_tcf_tle3", "nkd2_tcf_tle3")
)
parts: tuple[Component, ...] = (
    TleThreeContact(reader=factor, free=axin, bound=axin_bound).named("tle3_axin2"),
    TleThreeContact(reader=factor, free=nkd, bound=nkd_bound).named("tle3_nkd2"),
    RemodelerAccess(pool=factor).named("tle3_partition_access"),
    RemodelerAccess(pool=nkd).named("nkd2_tcf_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, axin_bound, nkd_bound)}
