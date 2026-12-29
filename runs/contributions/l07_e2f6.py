"""O75461. PMC534654 reports E2F6 occupancy of cdc6 during S/G2
and a shared distal site requirement with E2F3. Transfer that
competition to the human CDC6 program. Select preformed E2F6-DP1
units (PMID 9501179) and an optional transition window. Assume
functional exclusion of E2F3, without direct repression of a
prebound activator or recruitment of a particular Polycomb core.

At matched E2F3 compare E2F6 absent and supplied. Follow active
sites left for Tip60 recruitment, CDC6 RNA available for AGO2 and
CDC6 chains. Each newly blocked site holds one E2F6-DP1 unit,
no RB1. Include blocked sites in the CDC6 induction denominator
so that loss of a vacant site alone cannot boost transcription.
Conserve both dimer cohorts over this occupancy pulse.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_e2f as e
from runs.contributions.l04_cdc6 import induction
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class E2fSixSite(PromoterBinding):
    source = "Borrow E2F3 open-dependent association 1/(U T) and 2 T residence."


class Cdc6Allocation(Component):
    source = "Preserve l04_cdc6 effective 1 U background and original promoter weight."
    vacant: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    suppressed: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    _previous = active + masked + vacant + 1 * U
    adjust = control(target=output, replace=output.baseline * _previous / (_previous + blocked + suppressed))


factor = cell.stock(nucleus, "e2f6_dp1", U)
blocked = cell.stock(nucleus, "e2f6_dp1_promoter", U)
suppressed = cell.stock(nucleus, "cdca4_e2f3_promoter", U)
parts: tuple[Component, ...] = (
    E2fSixSite(free=factor, vacant=e.sites, bound=blocked, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=e.sites).named("e2f_distal_site_access"),
    # Site blocking here and the MGA:MAX complex of l04_mga_e2f6 both
    # draw E2F6:DP1, so its one policy sits here with the owner.
    RemodelerAccess(pool=factor).named("e2f6_dp1_access"),
    Cdc6Allocation(vacant=e.sites, active=e.active, masked=e.masked, blocked=blocked,
                   suppressed=suppressed, output=induction.induce),
)
start: dict[Stock, Quantity] = {factor: 0 * U, blocked: 0 * U, suppressed: 0 * U}
