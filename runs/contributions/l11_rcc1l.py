"""An optional intermembrane-space-facing RCC1L cohort.

PMID 28746876 reports an outer face of inner membrane population and
OPA1 exchange in biochemical assays. R03 Q96I51 row 614817 supports GEF
activity, but 614843 and doi:10.1186/s13578-021-00707-0 support a matrix
pool. Keep the latter out of reach. The default comparison excludes the
uncertain accessible cohort. Set its supply to 0.1 U/T and initial stock
to 1 U to include it. A cytosol index assumes rapid outer-membrane
equilibration of unbound nucleotides. No matrix GTP transport inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OpaExchange(Component):
    source = (
        "PMID 28746876. Track membrane-resident OPA1, not recruitment "
        "from cytosol. Use one GDP displaced per GTP loaded. Adopt the "
        "l10_cyclase exchange scale of one U/T at unit stocks. Assume "
        "one-T active lifetime before hydrolysis. OPA1 retained for reuse "
        "over this pulse. Count cycles rather than mitochondrial fusions."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    exchange = cycle(
        rate=loading * enzyme * donor * resting,
        per_cycle=[spend(1, donor), spend(1, resting), form(1, displaced), form(1, loaded)],
        publish_extent=True,
    )
    hydrolyze = flow(source=loaded, target=resting, rate=turnover * loaded, publish_total=True)


accessible = cell.stock(cytosol, "ims_facing_rcc1l", U)
resting = cell.stock(cytosol, "inner_membrane_opa1_gdp", U)
loaded = cell.stock(cytosol, "inner_membrane_opa1_gtp", U)
switch = OpaExchange(enzyme=accessible, donor=gtp, displaced=gdp, resting=resting, loaded=loaded)
supply = synthesis(accessible, 0 * U / T, source="Conditional supply to IMS-facing surface only.")
loss = degradation(accessible, 0.1 / T, source="Assume protein lifetime ten times active residence.")
parts: tuple[Component, ...] = (switch, supply, loss)
start: dict[Stock, Quantity] = {accessible: 0 * U, resting: 1 * U, loaded: 0 * U}
