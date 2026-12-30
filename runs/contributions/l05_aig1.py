"""Q9NVV5 RHEA:52052. PMID 27018888 supports AIG1-mediated
FAHFA hydrolysis. Select membrane-accessible 9-PAHSA. Assume
rapid palmitate partition into the cytosol-facing pool used by
ACSL1. Retain 9-hydroxystearate as a distinct product. Buffer
water and protons. No extracellular fatty acid uptake inferred.

Compare ACSL1 activation and CPT1 substrate at matched droplet
lipase and varied membrane AIG1. Each ester transfers one C16
chain into the palmitate pool, leaving the C18 backbone intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FahfaHydrolysis(Component):
    source = "Assume dilute membrane substrate and PNPLA2 unit-input hydrolysis scale."
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * ester,
                      per_cycle=[move(1, ester, hydroxy), form(1, acid)], publish_extent=True)


active, pahsa, hsa = (
    cell.stock(cytosol, name, U) for name in ("surface_active_aig1", "membrane_9_pahsa", "membrane_9_hydroxystearate")
)
parts: tuple[Component, ...] = (
    FahfaHydrolysis(enzyme=active, ester=pahsa, hydroxy=hsa, acid=palmitate),
    synthesis(active, 0 * U / T, source="Optional membrane AIG1 delivery."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for FATP2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, pahsa, hsa)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l05_aig1_active_access"),
)
