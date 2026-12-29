"""Q7Z3F1, PMID 36007018. Mammalian cholesterol sensing by
lysosomal LYCHOS. Assume rapid availability of LIPA-derived
sterol at the limiting membrane. Count one sterol in each
occupied state, unavailable for NPC2/NPC1 export until released.
Only free GATOR1 remains competent for the shared Rag GAP route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gator import gator1
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_msr1 import sterol
from runs.nuclear_inventory import cell


class SterolSensing(Component):
    source = (
        "One sensing equivalent per sterol and one intact GATOR1 "
        "per loaded site, with receptor oligomerization implicit. "
        "Borrow 1 T encounters at unit partners and 2 T residence "
        "from nutrient sensor assembly. Assume release of GATOR1 "
        "precedes sterol loss. Protect associated GAP from retirement."
    )
    sensor: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * sensor * sterol,
                    per_cycle=[move(1, sensor, loaded), spend(1, sterol)])
    release = cycle(rate=escape * loaded,
                    per_cycle=[move(1, loaded, sensor), form(1, sterol)])
    recruit = cycle(rate=recruitment * loaded * gap,
                    per_cycle=[move(1, loaded, complexed), spend(1, gap)], publish_extent=True)
    detach = cycle(rate=recovery * complexed,
                   per_cycle=[move(1, complexed, loaded), form(1, gap)])


sensor, loaded, held = (
    cell.stock(lysosome, "lychos_" + state, U) for state in ("free", "sterol", "sterol_gator1")
)
parts: tuple[Component, ...] = (
    SterolSensing(sensor=sensor, sterol=sterol, loaded=loaded, gap=gator1, complexed=held),
    Access(pool=sterol).named("lychos_npc_sterol_access"),
    Access(pool=loaded).named("lychos_sterol_access"),
)
# Optional finite surface cohort. No constitutive sterol trapping.
start: dict[Stock, Quantity] = {sensor: 0 * U, loaded: 0 * U, held: 0 * U}
