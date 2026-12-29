"""R-HSA-9770119 and PMID 15601845. Model cooperative mammalian E
assembly on the existing U2AF engagements. Assume a finite branch-point
SF1 pool and release on U2 commitment. Read U1 on the matching precursor
without withdrawing a second particle. Count protein commitments only.
Unproductive U2AF can dissociate when U1 is absent.

Compare 0.1 and 1 U SF1 at matched ACTB and ALDH2 for DDX46 substrate.
Count one each of SF1 and U2AF per early complex. No U2 is withdrawn
until the original recruitment cycle. Preserve downstream U2 recycling.

PMID 26420826 supports SF1 contact with SURP proteins including
SF3A1 in U2 and an effect on A complex formation. SF3A2 travels
as part of assembled SF3a. Require a transient encounter with mature
U2 for SF1 handoff, without inferring direct SF3A2 binding. Assume
half saturation at 1 U free U2 and retain the 0.5 T delay there for
both SF1 states. Compare limiting SF3A2 in the 15S pulse for SF1
residence and subsequent U2 occupancy.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, parameter, reads_amount, reads_flow, spend
from runs.contributions import l04_u1 as u1, l04_u2af as af
from runs.nuclear_inventory import cell, nucleus


class EarlyCommitment(Component):
    source = (
        "Assume 0.5 T capture at unit SF1 and 0.1 U occupied U1, then "
        "0.5 T handoff before U2 loading. Allow a 2 T unproductive dwell."
    )
    direct: Flow = reads_flow(U / T)
    occupied: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(4 / (U * T), nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    redirect = control(target=direct, replace=0 * direct.baseline)
    recognize = flow(source=auxiliary, target=recognized, rate=association * auxiliary * precursor / 4)
    release = flow(source=recognized, target=auxiliary, rate=off * recognized)
    capture = cycle(
        rate=association * factor * recognized * occupied / (occupied + 0.1 * U),
        per_cycle=[spend(1, recognized), spend(1, factor), form(1, early)],
    )
    advance = cycle(
        rate=recruitment * early * (2 * U) * particle / (particle + 1 * U),
        per_cycle=[spend(1, early), form(1, factor), form(1, joint)],
        publish_extent=True,
    )


actb_initial = cell.stock(nucleus, "actb_initial_u2af", U)
aldh2_initial = cell.stock(nucleus, "aldh2_initial_u2af", U)
sf1 = cell.stock(nucleus, "branchpoint_sf1", U)
actb = cell.stock(nucleus, "actb_u2af_sf1", U)
aldh2 = cell.stock(nucleus, "aldh2_u2af_sf1", U)
parts: tuple[Component, ...] = (
    af.FactorAccess(available=sf1).named("branchpoint_sf1_access"),
    af.FactorAccess(available=actb_initial).named("actb_u2af_access"),
    af.FactorAccess(available=aldh2_initial).named("aldh2_u2af_access"),
    EarlyCommitment(particle=af.free_u2, direct=af.actb.recognize, occupied=u1.actb_u1, recognized=actb_initial,
                    auxiliary=af.free_u2af, factor=sf1, early=actb,
                    precursor=af.tx.actb.precursor, joint=af.actb_u2af).named("actb_early"),
    EarlyCommitment(particle=af.free_u2, direct=af.aldh2.recognize, occupied=u1.aldh2_u1, recognized=aldh2_initial,
                    auxiliary=af.free_u2af, factor=sf1, early=aldh2,
                    precursor=af.tx.aldh2.precursor, joint=af.aldh2_u2af).named("aldh2_early"),
)
start: dict[Stock, Quantity] = {actb_initial: 0 * U, aldh2_initial: 0 * U, sf1: 1 * U, actb: 0 * U, aldh2: 0 * U}
