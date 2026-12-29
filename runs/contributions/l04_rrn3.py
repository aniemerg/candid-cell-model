"""R-HSA-73758, PMID 34887565, doi:10.1515/hsz-2023-0214.
Represent human initiation-competent Pol I with one RRN3. Model
a supplied additional RRN3 cohort competing for the same polymerase
and available SL1 slots as basal recruitment with implicit factors.
Pool early dissociation and return of competent RRN3 into promoter
escape. No specific phosphorylation state or order assumed.

Compare equal Pol I input with and without RRN3 for basal PIC
occupancy and productive Pol I delivered to PTRF. Count pair and
bound in both polymerase and RRN3 totals, only bound in promoter
totals. All elongation and precursor output remain downstream.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_sl1 as pol
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Rrn3Dock(Component):
    source = "Match 1/(U T) recruitment and 1/T clearance on existing SL1 slots."
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=loading * pair * pol.ac.recruitable.of(ready, opened, closed),
                 per_cycle=[move(1, pair, bound), spend(1, ready)])
    escape = cycle(rate=clearance * bound,
                   per_cycle=[move(1, bound, moving), form(1, ready), form(1, factor)],
                   publish_extent=True)


free = cell.stock(nucleus, "free_rrn3", U)
pair = cell.stock(nucleus, "rrn3_pol_i", U)
bound = cell.stock(nucleus, "rrn3_pol_i_sl1", U)
parts: tuple[Component, ...] = (
    Access(pool=pol.pol1_free).named("rrn3_pol_i_access"),
    Access(pool=pair).named("rrn3_pair_access"),
    # Assume 1 T unit-partner capture and 2 T residence as for other nuclear complexes.
    CapPartner(cap=pol.pol1_free, partner=free, occupied=pair, association=1 / (U * T)).named("rrn3_bind"),
    Rrn3Dock(ready=pol.sl1_ready, opened=pol.ac.opened, closed=pol.ac.closed, pair=pair, bound=bound,
             moving=pol.productive, factor=free),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U, bound: 0 * U}
