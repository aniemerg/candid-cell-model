"""Track a labeled external sphingosine-1-phosphate pulse.

Use 1 U outside S1P, zero initial free sphingosine and equal SPHK1
availability. Compare active and inactive PLPP3 through ATP-dependent
rephosphorylation. Count the base outside and inside in both forms.
Released phosphate stays outside. No automatic export of new S1P.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l09_sphingosine import lipid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class OuterLeafletSalvage(Component):
    source = (
        "O14495 GO:0042392 and GO:0005886. PMC9213771, human cellular "
        "S1P recycling, supports an extracellular-facing active site "
        "followed by base entry. Pool transbilayer passage and cytosolic "
        "availability as net uptake, assume buffered water and 1 T mean "
        "transit. Match l09_sphingosine phosphorylation at unit inputs."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[spend(1, substrate), form(1, base), form(1, phosphate)],
        publish_extent=True,
    )
    absorb = flow(source=base, target=inside, rate=entry * base, publish_total=True)


active = cell.stock(cytosol, "surface_plpp3", U)
outside_s1p = cell.stock(cytosol, "sphingosine_1_phosphate_outside", U)
outside_base = cell.stock(cytosol, "sphingosine_outside", U)
phosphate = cell.stock(cytosol, "phosphate_outside", U)
salvage = OuterLeafletSalvage(
    enzyme=active, substrate=outside_s1p, base=outside_base, phosphate=phosphate, inside=lipid,
)
supply = synthesis(active, 0.05 * U / T, source="Assume effective surface delivery at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow model ASCT1 surface lifetime.")
parts: tuple[Component, ...] = (
    salvage, supply, loss,
    # PLPP3 salvage here and the PLPP2 outer reaction in l06b_plpp2_s1p now
    # both draw this pool, which SPNS2 export (l08_spns2) fills. It carried
    # no ceiling, so the owner adds the one.
    Access(pool=outside_s1p).named("l06_plpp3_outside_s1p_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, outside_s1p: 0 * U, outside_base: 0 * U, phosphate: 0 * U}
