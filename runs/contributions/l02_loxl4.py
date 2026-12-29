"""Q96JB6 RHEA:24544. Secreted, copper-loaded LOXL4.

PMID 14551188 supports amine oxidase activity. PMC3700097 reports
type I collagen remodeling in an endothelial conditioned-medium study.
Assume one accessible lysine in the same type I cohort as LOX. Both
routes produce the allysine used for aldol formation. Use the shared
external oxygen and byproduct pools of l06_loxl2. The fraction of
peroxide accessible to PXDN is unresolved, assume rapid mixing.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l05_cp import oxygen
from runs.contributions.l06_loxl2 import ammonium
from runs.contributions.l09_bmp1 import aldehyde
from runs.contributions.l11_pxdn import peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeIOxidation(Component):
    source = (
        "Borrow LOXL2 effective 0.25/T at unit enzyme and oxygen, "
        "water buffered. Allow two site pools per T for LOX and LOXL4. "
        "Count one aldehyde, H2O2 and ammonium per event."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sites = share(substrate, capacity=limit * substrate, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * substrate * oxygen,
                    per_cycle=[move(1, substrate, product), spend(1, oxygen),
                               form(1, peroxide), form(1, ammonium)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_holo_loxl4", U)
parts: tuple[Component, ...] = (
    TypeIOxidation(enzyme=active, substrate=collagen, product=aldehyde, oxygen=oxygen,
                   peroxide=peroxide, ammonium=ammonium),
    synthesis(active, 0 * U / T, source="Optional secreted enzyme cohort."),
    degradation(active, 0.05 / T, source="Borrow LOX mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
