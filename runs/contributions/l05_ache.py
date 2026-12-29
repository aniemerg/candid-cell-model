"""P22303 RHEA:17561, Reactome R-HSA-372519. Count extracellular
anchored ACHE sites independent of oligomer size. Follow only free
acetylcholine, leaving receptor-bound ligand protected until release.
Use the same surface indexing as CHRNE, with buffered water and pH.
Assume 1/T turnover and a 1 U half-scale for a conditional cholinergic
pulse. Compare channel occupancy, CHT1 uptake and MCT1 acetate uptake.
One choline and one acetate per ester removed."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l11_chrne import ligand
from runs.contributions.l08_cht1 import outside
from runs.contributions.l08_mct1_pair import ac_out


class CleftHydrolysis(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    choline: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * active * ligand / (half + ligand),
        per_cycle=[spend(1, ligand), form(1, choline), form(1, acetate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "outside_ache_sites", U)
reaction = CleftHydrolysis(
    active=active,
    ligand=ligand,
    choline=outside,
    acetate=ac_out,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
