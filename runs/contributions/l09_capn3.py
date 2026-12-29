"""Optional skeletal-muscle patch indexed at the cytosolic membrane face.

R03 P20807 GO:0004198 IEA 199955. PMID 18334579 reports AHNAK cleavage
by CAPN3 and loss of dysferlin affinity of the cleaved fragments. Track
intact AHNAK and total cleaved material in parent equivalents. Do not
infer fragment counts, exact sites, or a membrane repair outcome.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleScaffold(Component):
    source = (
        "EC 3.4.22.54. Treat calcium as a rapidly equilibrated signal, "
        "neglecting buffering. Linearize activation at low calcium and "
        "absorb autolysis into effective enzyme loss. Assume only exposed "
        "AHNAK is cut. Match cutting and recruitment at unit inputs and "
        "allow rebinding after 2 T mean complex residence."
    )
    protease: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    dysferlin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    cut = flow(source=intact, target=fragments, rate=activity * protease * calcium * intact,
               publish_total=True)
    engage = cycle(
        rate=binding * dysferlin * intact,
        per_cycle=[spend(1, dysferlin), spend(1, intact), form(1, bound)],
    )
    release = cycle(
        rate=dissociation * bound,
        per_cycle=[spend(1, bound), form(1, dysferlin), form(1, intact)],
    )


capn3 = cell.stock(cytosol, "competent_capn3", U)
intact = cell.stock(cytosol, "available_ahnak", U)
fragments = cell.stock(cytosol, "cleaved_ahnak_equivalents", U)
dysferlin = cell.stock(cytosol, "available_dysferlin", U)
bound = cell.stock(cytosol, "dysferlin_ahnak", U)
scaffold = MuscleScaffold(protease=capn3, calcium=calcium, intact=intact, fragments=fragments,
                          dysferlin=dysferlin, bound=bound)
parts: tuple[Component, ...] = (
    scaffold, Access(pool=intact).named("ahnak_access"),
    synthesis(capn3, 0 * U / T, source="Optional preassembled muscle protease pulse."),
    degradation(capn3, 0.5 / T, source="Assume turnover over 2 T to resolve transient activity."),
)
# Supply AHNAK, CAPN3 and a shared calcium pulse in the muscle comparison.
start: dict[Stock, Quantity] = {
    capn3: 0 * U, intact: 0 * U, fragments: 0 * U, dysferlin: 0.5 * U, bound: 0 * U,
}
