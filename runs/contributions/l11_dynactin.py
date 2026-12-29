"""Tripartite motor recruitment and delivery of a generic retrograde cargo pulse.

The preassembled dynactin stock includes the P60709(1) in CPX-26352,
independent of the newly translated ACTB cohort. Follow redistribution
of existing motors over a short interval with negligible protein turnover.
All initial amounts are synthetic U of intact complexes or cargo equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DynactinRecruitment(Component):
    source = (
        "R03 CPX-26352 Description, ECO:0005544. PMID 24986880 Fig 3, "
        "recombinant human dynein with porcine dynactin and BICD2N in vitro: "
        "about 23% unidirectional movement with all three present. Use the "
        "three-way dependence for processive transport. Assume one dynein, "
        "one dynactin and one adaptor dimer per active complex. For unit "
        "totals, 0.5*(1-x)^3 = x gives x ~0.23 at equilibrium. This is an "
        "illustrative scale only: motility is not occupancy and experimental "
        "mixing ratios differed. Assume a one-T mean residence time."
    )
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    # l01_knl.CoronaLoading owns dynactin access. Use its illustrative 2/T
    # ceiling for dynein as well. Each granted cycle still takes one pair
    # and returns both members together via its own release route.
    ceiling = parameter(2 / T, nonnegative=True)
    motor_access = share(motor, capacity=ceiling * motor, grant=proportional)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=association * motor * scaffold * adaptor,
        per_cycle=[spend(1, motor), spend(1, scaffold), spend(1, adaptor), form(1, active)],
    )
    dissociate = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, motor), form(1, scaffold), form(1, adaptor)],
    )


class RetrogradeDelivery(Component):
    source = (
        "PMID 24986880, ATP-supported minus-end movement. Assume available "
        "microtubules and rapid load exchange. Set delivery to one cargo U "
        "per T at unit inputs, with one shared ATP equivalent per cargo U "
        "absorbing multiple motor steps. Omit phosphate, water and distance."
    )
    active: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    carry = cycle(
        rate=activity * active * waiting * atp,
        per_cycle=[spend(1, waiting), spend(1, atp), form(1, delivered), form(1, adp)],
        publish_extent=True,
    )


dynein = cell.stock(cytosol, "free_cytoplasmic_dynein_1", U)
dynactin = cell.stock(cytosol, "free_dynactin", U)
bicd2 = cell.stock(cytosol, "available_bicd2_dimers", U)
active = cell.stock(cytosol, "dynein_dynactin_bicd2", U)
waiting = cell.stock(cytosol, "bicd2_cargo_waiting", U)
delivered = cell.stock(cytosol, "bicd2_minus_end_cargo", U)
recruitment = DynactinRecruitment(motor=dynein, scaffold=dynactin, adaptor=bicd2, active=active)
transport = RetrogradeDelivery(
    active=active, waiting=waiting, delivered=delivered, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (recruitment, transport)
start: dict[Stock, Quantity] = {
    dynein: 1 * U, dynactin: 1 * U, bicd2: 1 * U, active: 0 * U, waiting: 1 * U, delivered: 0 * U,
}
