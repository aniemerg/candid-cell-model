"""Q9HBH0 RHEA:19669, PMID 15668168. Follow a membrane pulse
of Rif-GTP with mDia2 (human DIAPH3, distinct from DIAPH2).
Use the active encounter as a proxy for available processive ends.
Count polymer subunits only, without predicting protrusion geometry.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_diaph2 import ForminGrowth
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class RifSwitch(Component):
    source = (
        "Assume one effective RHOF-GTP contact opens a DIAPH3 dimer. "
        "Use 1/T capture at unit inputs, cap free allocation at 2/T, "
        "and borrow RAC1 0.25/T effective hydrolysis in either state. "
        "Return the dimer on hydrolysis. Water buffered, no exchange "
        "during this pulse. Borrow l12_diaph2 growth per active dimer."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    recruit = cycle(rate=binding * active * resting,
                    per_cycle=[move(1, active, engaged), spend(1, resting)])
    decay = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, inactive), form(1, pi)])
    reset = cycle(rate=hydrolysis * engaged,
                  per_cycle=[move(1, engaged, inactive), form(1, resting), form(1, pi)], publish_extent=True)


active, inactive, resting, engaged = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_rhof_gtp", "membrane_rhof_gdp", "diaph3_dimer", "rhof_gtp_diaph3",
    )
)
switch = RifSwitch(active=active, inactive=inactive, resting=resting, engaged=engaged, pi=phosphate_c)
growth = ForminGrowth(active=engaged, monomer=actb_protein, polymer=filament).named("diaph3_growth")
parts: tuple[Component, ...] = (switch, growth)
# Each engaged unit holds one bound guanine and one formin dimer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inactive, resting, engaged)}
