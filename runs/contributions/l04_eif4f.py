"""R-HSA-72631, PMID 8449919. Model the 1:1:1 eIF4E:eIF4G:eIF4A1
complex on an existing eIF4E-capped H1-0 message. Assume sequential
capture, not a required binding order. Capture pauses basal loading
and cap loss. Allow unsuccessful encounters to reverse. On successful
loading, return both recruited factors, retain the capped message and
finish via the existing H1-0 ribosome pool. Assume fast 43S formation.
Use one ATP as in MAP1B recruitment, not a measured hydrolysis count.

Compare matched H1-0 input with and without MAP1B for free eIF4G and
H1-0 recruitment. Count both recruited states in H1-0, eIF4E and
eIF4G totals and only complete in the eIF4A1 total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_h10_export as host, l05_cap as cap, l05_eif4a as helicase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class H10Loading(Component):
    source = "Assume 1 T per assembled complex at unit ATP and free ribosome as in basal initiation."
    complete: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    initiate = cycle(
        rate=loading * complete * free * atp,
        per_cycle=[move(1, complete, capped), form(1, scaffold), form(1, enzyme),
                   move(1, free, engaged), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


paired = cell.stock(cytosol, "h1_0_eif4e_eif4g", U)
complete = cell.stock(cytosol, "h1_0_eif4f", U)
parts: tuple[Component, ...] = (
    # Borrow MAP1B 2/(U T) capture and 0.5/T release, with 2/T access.
    Access(pool=host.template).named("h10_cap_access"),
    Access(pool=paired).named("h10_eif4g_access"),
    Access(pool=complete).named("h10_eif4f_access"),
    cap.CapPartner(cap=host.template, partner=cap.scaffold, occupied=paired).named("h10_eif4g_bind"),
    cap.CapPartner(cap=paired, partner=helicase.active, occupied=complete).named("h10_eif4a_bind"),
    H10Loading(complete=complete, capped=host.template, scaffold=cap.scaffold, enzyme=helicase.active,
               free=host.tr.free, engaged=host.engaged, atp=helicase.energy.atp_c,
               adp=helicase.energy.adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {paired: 0 * U, complete: 0 * U}
