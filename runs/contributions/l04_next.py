"""A conditional short capped promoter-upstream RNA pulse.

R-HSA-9934522. Human co-purification and transcript analyses
(PMC3923317) support ZC3H18 linking CBC:ARS2 to NEXT and nuclear
exosome targeting. Assume one CBCA per supplied short RNA. For a
fixed-factor comparison move equal amounts of CBC and SRRT from
l09_srrt.free and srrt into the supplied CBCA substrate. Ordinary
Am messages are outside this degradation cohort. NEXT represents
active MTR4:ZCCHC8:RBM7, with helicase work buffered. Treat the
RRP6-associated nuclear exosome as mobile between nucleolus and
nucleoplasm. Bound enzymes are protected until substrate clearance.

At matched substrate compare 0.1 and 1 U ZC3H18. Track availability
of RRP6 for 5'ETS disposal and return of CBC and SRRT for cap capture.
Substrate plus tethered plus docked plus digested is constant. Count
one exosome in docked and one bridge and NEXT in both complexes.
Digest units count bodies. Track residual caps separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_srrt as cap, l04_zcchc7 as spacer
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NextTargeting(Component):
    source = (
        "R-HSA-9934522. Pool bridge recruitment with NEXT binding. "
        "Assume 1 T per step at unit partners like SRRT, and 2/T access "
        "for competition between enzyme recruitment and free removal."
    )
    cargo: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    srrt: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    tether = parameter(1 / (U * U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    clearance = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=tether * cargo * bridge * adaptor,
        per_cycle=[spend(1, cargo), spend(1, bridge), spend(1, adaptor), form(1, tethered)],
    )
    dock = cycle(
        rate=recruit * tethered * exosome,
        per_cycle=[spend(1, tethered), spend(1, exosome), form(1, docked)],
        publish_extent=True,
    )
    digest = cycle(
        rate=clearance * docked,
        per_cycle=[spend(1, docked), form(1, exosome), form(1, bridge), form(1, adaptor),
                   form(1, cbc), form(1, srrt), form(1, digested), form(1, remnant)],
        publish_extent=True,
    )


cargo = cell.stock(nucleus, "cbca_prompt", U)
bridge = cell.stock(nucleus, "free_zc3h18", U)
adaptor = cell.stock(nucleus, "active_next_complex", U)
tethered = cell.stock(nucleus, "next_zc3h18_cbca_prompt", U)
docked = cell.stock(nucleus, "exosome_next_cbca_prompt", U)
digested = cell.stock(nucleus, "digested_prompt_equivalents", U)
remnant = cell.stock(nucleus, "residual_short_caps", U)
route = NextTargeting(cargo=cargo, bridge=bridge, adaptor=adaptor, tethered=tethered,
                      exosome=spacer.rrp6, docked=docked, cbc=cap.free, srrt=cap.srrt,
                      digested=digested, remnant=remnant)
parts: tuple[Component, ...] = (
    route,
    synthesis(adaptor, 0.1 * U / T, source="Effective supply of assembled NEXT."),
    degradation(adaptor, 0.1 / T, source="Borrow RRP6 10 T lifetime for free NEXT."),
)
start: dict[Stock, Quantity] = {
    cargo: 0 * U, bridge: 1 * U, adaptor: 1 * U, tethered: 0 * U, docked: 0 * U, digested: 0 * U, remnant: 0 * U,
}


class NextAccess(Component):
    source = "Shared 2/T recruitment and free turnover ceiling for both CBCA routes."
    adaptor: Stock = reads_amount(U)
    exosome: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(exosome, capacity=ceiling * exosome, grant=proportional)
    availability = share(adaptor, capacity=ceiling * adaptor, grant=proportional)


parts += (NextAccess(adaptor=adaptor, exosome=spacer.rrp6),)
