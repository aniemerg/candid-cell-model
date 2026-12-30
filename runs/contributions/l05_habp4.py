"""Optional reversible preservation of unengaged cytosolic ribosomes.

Q5JVS0. doi:10.1038/s41586-022-05623-y identifies the Habp4-eEF2
module on dormant zebrafish and Xenopus ribosomes. Test conservation
in a human cohort as a hypothesis. Only this module is resolved. No
assumption about DAP occupancy or a physiological human release time.
Use one existing initiation unit for one empty assembled 80S, lumping
joining and splitting. This is storage without translocation or peptide
production. Compare eEF2 reporter completion and competing starts with
equal total ribosomes and eEF2 across HABP4 pulses. Include each dormant
unit once in each of the three protein or particle balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l06_eef2 import active
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DormantRibosomes(Component):
    source = (
        "Assume concerted capture at 1/T per free 80S at unit factor "
        "amounts and 4 T storage, eight eEF2 reporter turnover times."
    )
    habp4: Stock = reads_amount(U)
    eef2: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    dormant: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    store = cycle(rate=binding * free * habp4 * eef2,
                  per_cycle=[move(1, free, dormant), spend(1, habp4), spend(1, eef2)], publish_extent=True)
    resume = cycle(rate=release * dormant,
                   per_cycle=[move(1, dormant, free), form(1, habp4), form(1, eef2)], publish_extent=True)


habp4 = cell.stock(cytosol, "free_habp4", U)
dormant = cell.stock(cytosol, "dormant_habp4_eef2_80s", U)
parts: tuple[Component, ...] = (
    DormantRibosomes(habp4=habp4, eef2=active, free=free, dormant=dormant),
    SubunitAccess(free=habp4).named("habp4_access"),
    synthesis(habp4, 0 * U / T, source="Optional cohort."),
    degradation(habp4, 0.05 / T, source="Borrow free eEF2 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {habp4: 0 * U, dormant: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_habp4 = measured_lifetime("HABP4", habp4)
parts = life_habp4.renew(parts)
start.update(life_habp4.start)
