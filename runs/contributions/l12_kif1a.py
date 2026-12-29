"""Q12756. Optional neuronal sorting of VAMP2-bearing precursors.

PMID 7539720 identifies anterograde KIF1A cargo. PMC10365837 reports
KIF1A-dependent movement of VAMP2-marked precursors in mouse cortical
axons. Assume delivery of one VAMP2 equivalent per cargo into the
shared synaptic vesicle compartment. No fixed number per vesicle or
direct VAMP2 binding to motor inferred. Avoid equating these carriers
with all glutamate-containing vesicles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_snap23 import vamp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AxonalDelivery(Component):
    source = (
        "Interpret the BAG6-derived VAMP2 pool as accessible after Golgi "
        "arrival. Assume permissive adaptors, one functional motor team "
        "per cargo and 1 T capture at unit free motor. Borrow l12_kif5c "
        "track access and one pooled ATP equivalent per transit. Include "
        "motor recycling in the transit delay. Buffer water."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cargo, capacity=ceiling * cargo, grant=proportional)
    availability = share(motor, capacity=ceiling * motor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    select = cycle(rate=capture * cargo * motor,
                   per_cycle=[move(1, cargo, loaded), spend(1, motor)])
    arrive = cycle(rate=travel * loaded * atp * track / (track + 1 * U),
                   per_cycle=[move(1, loaded, terminal), move(1, atp, adp),
                              form(1, pi), form(1, motor)], publish_extent=True)


motor = cell.stock(cytosol, "available_kif1a_teams", U)
loaded = cell.stock(cytosol, "kif1a_vamp2_precursor", U)
terminal = cell.stock(vesicle, "delivered_vamp2", U)
route = AxonalDelivery(motor=motor, cargo=vamp, loaded=loaded, track=polymer,
                       terminal=terminal, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(motor, 0 * U / T, source="Conditional neuronal motor pulse."),
    degradation(motor, 0.02 / T, source="Borrow KIF17 free motor lifetime."),
)
# Compare VAMP2 available to SNAP23 if both destinations are competent.
# Include loaded in motor and VAMP2 totals, terminal in VAMP2 only.
start: dict[Stock, Quantity] = {motor: 0 * U, loaded: 0 * U, terminal: 0 * U}
