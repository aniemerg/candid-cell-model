"""P30040. PMC2682600 supports ERp29 stabilization of monomeric
Cx43 in epithelial cells and assembly after ER exit. Select the
inserted portion of the nascent GJA1 pool with luminal loops
exposed. A free chain can still mature through l01_foxj2_gja1.
Track premature assembly as retained chain equivalents without
assigning an oligomer size. No disulfide isomerase step.

At matched GJA1 synthesis vary luminal ERp29 and compare COPII
use and surface connexon assembly. Include one GJA1 per held unit,
one per retained equivalent and six per exported hexamer. Count
one functional ERp29 dimer per protected unit. Release it in ER
as a simplifying limit before onward transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_foxj2_gja1 import precursor, er
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonomerProtection(Component):
    source = (
        "Assume 1 T capture at unit available dimers. Match the "
        "2 T basal folding delay for release. Assume a dense ER "
        "patch with premature association half as fast as folding."
    )
    free: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    binding = parameter(1 / (U*T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    early = parameter(0.25 / T, nonnegative=True)
    protect = cycle(rate=binding * free * nascent, per_cycle=[move(1, nascent, held), spend(1, free)])
    deliver = cycle(rate=release * held, per_cycle=[move(1, held, folded), form(1, free)], publish_extent=True)
    retain = flow(source=nascent, target=retained, rate=early * nascent, publish_total=True)


free, held, retained = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_erp29_dimers", "er_erp29_gja1", "er_premature_gja1_subunits",
))
parts: tuple[Component, ...] = (
    MonomerProtection(free=free, nascent=precursor, held=held, folded=er, retained=retained),
    Access(pool=precursor).named("nascent_gja1_access"),
    Access(pool=free).named("erp29_access"),
    synthesis(free, 0 * U/T, source="Optional mature ERp29 dimer supply."),
    degradation(free, 0.05/T, source="Assume free lifetime ten folding times. Hepatocyte hours do not fix T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
