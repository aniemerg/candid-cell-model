"""Recycle eIF6-bound cytosolic large subunits to the shared joining pool.

Q7Z2Z2 RHEA:19669, PMID 21536732 support SBDS-dependent EFL1 coupling
of GTP hydrolysis to eIF6 release. PMC8943182 motivates rebinding on
mature subunits. Use l05_processome.spare, which includes released 60S
from LSG1. No additional ribosomes. One successful cycle returns eIF6
and one 60S at the cost of one GTP. Assume buffered water, rapid GDP
exchange and no futile hydrolysis.

Vary free EFL1 at matched eIF6 and SBDS pulse. Count eIF6 in free,
blocked and engaged forms, likewise SBDS in free and engaged. Count
both intermediates as unavailable large subunits. Follow pairing with
40S and GTP left for other translation factors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l05_processome import spare
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AntiAssociation(Component):
    source = (
        "Assume one eIF6, SBDS and EFL1 per occupied 60S. Treat capture "
        "of SBDS and GTP-loaded EFL1 as a single low-load encounter. "
        "Choose 1/T rates at unit inputs, half the basal unit-input 40S "
        "pairing hazard. Share free enzyme up to 2/T with retirement."
    )
    large: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    encounter = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    block = cycle(rate=binding * large * inhibitor,
                  per_cycle=[move(1, large, blocked), spend(1, inhibitor)], publish_extent=True)
    dock = cycle(rate=encounter * blocked * partner * enzyme * donor,
                 per_cycle=[move(1, blocked, engaged), spend(1, partner), spend(1, enzyme), spend(1, donor)])
    rescue = cycle(rate=release * engaged,
                   per_cycle=[move(1, engaged, large), form(1, inhibitor), form(1, partner),
                              form(1, enzyme), form(1, spent), form(1, pi)], publish_extent=True)


efl1, eif6, sbds, blocked, engaged = (
    cell.stock(cytosol, name, U) for name in (
        "free_efl1", "free_eif6", "free_sbds", "eif6_60s", "eif6_60s_sbds_efl1_gtp",
    )
)
route = AntiAssociation(large=spare, inhibitor=eif6, blocked=blocked, partner=sbds,
                        enzyme=efl1, engaged=engaged, donor=gtp, spent=gdp, pi=phosphate_c)
supply = synthesis(efl1, 0 * U / T, source="Optional free factor supply alongside closed SBDS and eIF6 pulses.")
loss = degradation(efl1, 0.05 / T, source="Borrow ABCE1 free lifetime of 20 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (efl1, eif6, sbds, blocked, engaged)}


# EFL1 (UniProt Q7Z2Z2, RHEA:19669) supplies the cytosol pool read by AntiAssociation.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EFL1", efl1, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
