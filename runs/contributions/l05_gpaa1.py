"""O43292, PMID 37684232 and doi:10.1038/s41594-022-00726-6.
Reserve one each PIGK, PIGU, PIGT and PIGS per GPAA1 to supply
the existing GPI transamidase. The matched four-chain allotment
does not imply a stable assembly intermediate. Only assembled
complex transfers anchors. Use split inputs in place of default
l02_pigk preload and direct replacement for the comparison.

Select l02_pigk precursor as Q86UN3 in a dedicated pulse. After
PGAP3/2 remodeling, redistribute already delivered cargo to the
MAG-accessible surface pool of l05_ngr2. Assume permissive
sialylation. No extra receptor input. Compare GT1b occupancy at
matched scaffold supply over GPAA1 input. Count one GPAA1 per
complex until retirement and one anchor per receptor after transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l02_pigk import complex_pool
from runs.contributions.l05_ngr2 import surface
from runs.contributions.l11_pgap3 import surface as delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransamidaseAssembly(Component):
    source = (
        "Lump final stable assembly into a 1/(U T) encounter "
        "as in SPC assembly. Use a finite precursor pulse, "
        "with l02_pigk owning assembled turnover."
    )
    gpaa1: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=assembly * gpaa1 * partners,
                     per_cycle=[move(1, gpaa1, active), spend(1, partners)], publish_extent=True)


class AxonalAccess(Component):
    source = (
        "Optional lateral redistribution at suggested 0.5/T "
        "matching surface delivery. Off for generic GPI cargo."
    )
    arriving: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    rate = parameter(0 / T, nonnegative=True)
    expose = flow(source=arriving, target=accessible, rate=rate * arriving, publish_total=True)


gpaa1 = cell.stock(cytosol, "er_available_gpaa1", U)
partners = cell.stock(cytosol, "er_pigk_pigu_pigt_pigs_sets", U)
delivery = AxonalAccess(arriving=delivered, accessible=surface)
parts: tuple[Component, ...] = (
    TransamidaseAssembly(gpaa1=gpaa1, partners=partners, active=complex_pool), delivery,
)
start: dict[Stock, Quantity] = {gpaa1: 0 * U, partners: 0 * U}
