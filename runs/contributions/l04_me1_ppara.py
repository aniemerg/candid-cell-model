"""R-HSA-1989756 and PMID 19710929. Select a hepatic ME1
increment coactivated by NCOA1 at a PPARA:RXR element. Use a
single transcription allocation with l04_nrf_me1. Occupancy limits
simultaneous initiation from a given locus unit. Distinct underlying
DNA elements could coexist. No physical overlap inferred.

At fixed 0.001 U responsive ME1 sites and small Maf availability
vary PPARA. Follow NFE2L2 freed for NQO1, ME1 RNA and malate
conversion. Include primed and productive sites with vacant and
both NFE2L2-bound states and one receptor per new site. Only
productive holds NCOA1. No second translation or enzyme supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_nrf_me1 as me, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l07_cpt1a import CptSite
from runs.contributions.l07_ncoa1 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.nuclear_inventory import cell, nucleus


primed = cell.stock(nucleus, "me1_ppara_rxr", U)
productive = cell.stock(nucleus, "me1_ppara_ncoa1", U)
parts: tuple[Component, ...] = (
    # Match hepatic FATP1 unit encounters and 2 T dwell.
    CptSite(free=receptor, vacant=me.site, bound=primed, opened=ac.opened, closed=ac.closed).named("me1_ppara"),
    Access(pool=primed).named("me1_ppara_access"),
    Coactivation(reader=free, free=primed, bound=productive).named("me1_ncoa1"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=productive, message=me.message).named("me1_ppara_output"),
)
start: dict[Stock, Quantity] = {primed: 0 * U, productive: 0 * U}
