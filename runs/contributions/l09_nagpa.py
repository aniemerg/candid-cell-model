"""Index trans-Golgi membrane patches using l08_ap5's cytosol convention.

Luminal cargo and detached GlcNAc stay on these patches until sorted.
Do not pool the sugar with free cytosolic or lysosomal GlcNAc. Track
one phosphodiester per client and preserve whether it left covered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_ap5 import arrived
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Uncover(Component):
    source = (
        "R03 Q9UK23 GO:0003944 (TAS 749774, RHEA:24372 IEA 749773) "
        "and GO:0032580 (IEA 749782). Water buffered. Assume 1 T mean "
        "hydrolysis time at unit membrane-associated active NAGPA."
    )
    active: Stock = reads_amount(U)
    covered: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * covered,
        per_cycle=[spend(1, covered), form(1, exposed), form(1, sugar)],
        publish_extent=True,
    )


class HydrolaseSorting(Component):
    source = (
        "PMC2906551 CI-MPR domain 5 and mouse L-cell uptake support "
        "phosphodiester recognition. PMC2762139 mouse uncovering deficiency "
        "supports weaker residual sorting. Assume 1/4 efficiency, rapid "
        "receptor reuse and one added receptor equivalent per retrieved "
        "AP-5 pathway membrane unit (PMC5806898, HeLa CIMPR retrieval). "
        "The returned fraction and absolute sorting rate are unknown."
    )
    returned: Stock = reads_amount(U)
    covered: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    sorted_diester: Stock = reads_amount(U)
    sorted_monoester: Stock = reads_amount(U)
    resident = parameter(0.25 * U, nonnegative=True)
    density = parameter(1, nonnegative=True)
    sorting = parameter(1 / (U * T), nonnegative=True)
    residual = parameter(0.25, within=(0, 1))
    bypass = flow(
        source=covered, target=sorted_diester,
        rate=residual * sorting * (resident + density * returned) * covered,
    )
    route = flow(
        source=exposed, target=sorted_monoester,
        rate=sorting * (resident + density * returned) * exposed,
    )


active = cell.stock(cytosol, "golgi_active_nagpa", U)
covered = cell.stock(cytosol, "golgi_hydrolase_phosphodiester", U)
exposed = cell.stock(cytosol, "golgi_hydrolase_m6p", U)
sugar = cell.stock(cytosol, "golgi_luminal_glcnac", U)
diester = cell.stock(cytosol, "sorted_covered_hydrolases", U)
monoester = cell.stock(cytosol, "sorted_uncovered_hydrolases", U)
supply = synthesis(active, 0.1 * U / T, source="Assume assembly and activation maintain 1 U.")
loss = degradation(active, 0.1 / T, source="Assume 10 T lifetime compared with 1 T hydrolysis.")
uncover = Uncover(active=active, covered=covered, exposed=exposed, sugar=sugar)
sorting = HydrolaseSorting(returned=arrived, covered=covered, exposed=exposed,
                           sorted_diester=diester, sorted_monoester=monoester)
parts: tuple[Component, ...] = (
    supply, loss, uncover, sorting, Access(pool=covered).named("covered_hydrolase_access"),
)
# One synthetic hydrolase pulse with 0.25 U resident sorting capacity.
start: dict[Stock, Quantity] = {
    active: 1 * U, covered: 1 * U, exposed: 0 * U, sugar: 0 * U,
    diester: 0 * U, monoester: 0 * U,
}
