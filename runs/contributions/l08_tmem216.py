"""Optional transition-zone assembly controls one membrane cargo class.

Q9P0N5 rows 729243 and 729250 (NAS). PMID 21725307 found TMEM216 in
a Tectonic-containing complex and tissue-specific ciliary composition
defects upon loss of other complex members. Test a partial constraint on
the TULP3 receptor cohort. No measured dependence for that GPCR inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tulp3 import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZoneAssembly(Component):
    source = (
        "Model prepositioned Tectonic scaffold opportunities, distinct from "
        "the NPHP5 gate. Treat other partners including CEP290 as permissive. "
        "Limit the existing loaded-to-ciliary transfer rather than synthesis "
        "or cytosolic loading. Delayed entry retains core sites and TULP3."
    )
    mobile: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    # At 1 U of each partner, equilibrium occupancy is 0.5 U. Raise
    # passage from half to all of the basal TULP3 demand at that level.
    recruitment = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    aid = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=recruitment * mobile * scaffold,
                 per_cycle=[spend(1, mobile), spend(1, scaffold), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, scaffold), form(1, mobile)])
    passage = share(cargo, capacity=(basal + aid * occupied) * cargo, grant=proportional)


mobile = cell.stock(cytosol, "available_tmem216", U)
scaffold = cell.stock(cytosol, "tectonic_zone_sites", U)
occupied = cell.stock(cytosol, "tmem216_zone_sites", U)
zone = ZoneAssembly(mobile=mobile, scaffold=scaffold, occupied=occupied, cargo=loaded)
# Docking here and the TMEM216 loss in l12_tmem138_crm both spend this
# pool, so the owner declares its one proportional allocation policy.
parts: tuple[Component, ...] = (zone, Access(pool=mobile).named("available_tmem216_access"))
# Closed assembly pulse alongside l11_tulp3, one site per recruited unit.
start: dict[Stock, Quantity] = {mobile: 0 * U, scaffold: 0 * U, occupied: 0 * U}
