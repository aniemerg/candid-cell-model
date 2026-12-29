"""P60763 RHEA:19669. Conditional membrane-associated RAC3:GTP pulse.

Reactome R-HSA-9018808 lists WASF1/CYFIP1 effector association.
doi:10.1038/s41467-022-33174-3 resolves the activating A site of the
WAVE complex for RAC1. Transfer that single-site mechanism to RAC3 as
a hypothesis with the distal site unresolved. Count preassembled WRC
separately from CYFIP1:FMRP, on the cytosolic face of the membrane.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RacPulse(Component):
    source = (
        "Assume one active RAC3 per accessible WRC, 1 T capture at "
        "unit WRC and 2 T residence. Treat only free RAC3 as accessible "
        "to hydrolysis, borrowing 0.25/T reset from l08_bloc3. Track "
        "already bound nucleotide with its protein, no recharging. "
        "At one occupied U add recruitment at the basal Arp2/3 scale. "
        "Existing branch growth and detachment handle the product."
    )
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    wrc: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    capture = parameter(0.7 / (U * U * T), nonnegative=True)
    dock = cycle(rate=association * active * wrc,
                 per_cycle=[move(1, active, engaged), spend(1, wrc)])
    detach = cycle(rate=release * engaged, per_cycle=[move(1, engaged, active), form(1, wrc)])
    hydrolysis = cycle(rate=reset * active, per_cycle=[move(1, active, inactive), form(1, pi)],
                       publish_extent=True)
    recruit = flow(source=free, target=recruited, rate=capture * engaged * free * track,
                   publish_total=True)


active = cell.stock(cytosol, "rac3_gtp", U)
inactive = cell.stock(cytosol, "rac3_gdp", U)
wrc = cell.stock(cytosol, "available_wave1_complex", U)
engaged = cell.stock(cytosol, "rac3_gtp_wave1_complex", U)
route = RacPulse(active=active, inactive=inactive, pi=phosphate_c, wrc=wrc, engaged=engaged,
                 free=arp.free, track=filament, recruited=arp.bound)
parts: tuple[Component, ...] = (route,)
# At fixed total RAC3 vary GTP fraction and follow ACTB polymerization.
# Engaged counts in both WRC and RAC3 totals, hydrolysis releases one Pi.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inactive, wrc, engaged)}
