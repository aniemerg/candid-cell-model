"""Q7Z3B1. PMID 27940359 reports NEGR1 association and increased
NPC2 stability. Restrict to an optional internalized GPI-anchored
NEGR1 cohort with its binding surface facing the lumen. The precise
location and stoichiometry of the protective encounter are unknown.
Use l09_npc2 endolysosomal convention. Assume bound NPC2 sheltered
from loss and temporarily unavailable for sterol transfer.

Compare NPC1 export during and after a finite NPC2 pulse with its
ongoing supply set to zero. Protection can reduce immediate free
carrier despite preserving total NPC2. Count one NPC2 and one NEGR1
in held. No extra cholesterol or change to the handoff chemistry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_npc2 import npc2
from runs.nuclear_inventory import cell


class CarrierProtection(Component):
    source = __doc__
    sites: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    # Assume binding and release rapid against the 10 T free lifetime:
    # 1 T encounters at unit sites, 2 T residence and 2/T combined cap.
    limit = parameter(2 / T, nonnegative=True)
    access = share(carrier, capacity=limit * carrier, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    protect = cycle(rate=bind * carrier * sites,
                    per_cycle=[move(1, carrier, held), spend(1, sites)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, carrier), form(1, sites)],
                    publish_extent=True)


sites = cell.stock(lysosome, "luminal_negr1_sites", U)
held = cell.stock(lysosome, "negr1_npc2", U)
parts: tuple[Component, ...] = (
    CarrierProtection(sites=sites, carrier=npc2, held=held),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
