"""R03 CPX-2319 Description names POLR1A as an SCF-FBXL14 substrate.

PMC9727647 reports stress-dependent degradation of RPA194 in human
A375 cells with residual loss upon FBXL14 depletion. Restriction to
stalled elongating complexes is a hypothesis. Count one POLR1A per
polymerase. Tagged units leave the reusable pool. Their subsequent
disposal is unresolved and does not debit cytosolic proteasomes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l07_sl1 import productive
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PolymeraseStress(Component):
    source = (
        "PMC9727647 motivates an optional stress pulse, off by default. "
        "Borrow the illustrative completion scale of 0.5/T from l07_sl1 "
        "for restart and assume slower residual loss. Resumed polymerases "
        "still need to complete for a 47S transcript to appear."
    )
    elongating: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    stress = parameter(0 / T, nonnegative=True)
    restart = parameter(0.5 / T, nonnegative=True)
    residual = parameter(0.1 / T, nonnegative=True)
    pause = flow(source=elongating, target=stalled, rate=stress * elongating)
    resume = flow(source=stalled, target=elongating, rate=restart * stalled)
    retire = flow(source=stalled, target=retired, rate=residual * stalled)


class PolITagging(Component):
    source = (
        "CPX-2319 GO:0061630, ligase roster inferred by paralogy. Assume "
        "one precharged donor package per polymerase committed to disposal. "
        "Chain length unresolved. One T per commitment at unit ligase and donor."
    )
    ligase: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(
        rate=activity * ligase * stalled * donor,
        per_cycle=[spend(1, stalled), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_scf_fbxl14", U)
stalled = cell.stock(nucleus, "stalled_pol_i", U)
retired = cell.stock(nucleus, "retired_pol_i", U)
donor = cell.stock(nucleus, "polr1a_ubiquitin_donor_packages", U)
tagged = cell.stock(nucleus, "tagged_polr1a", U)
fbxl14 = cell.stock(nucleus, "free_fbxl14", U)
supply = synthesis(fbxl14, 0.1 * U / T, source="Original assembly supply now enters before SCF recruitment.")
loss = degradation(active, 0.1 / T, source="Synthetic 10 T lifetime, longer than one stall.")
stress = PolymeraseStress(elongating=productive, stalled=stalled, retired=retired)
tagging = PolITagging(ligase=active, stalled=stalled, donor=donor, tagged=tagged)
parts: tuple[Component, ...] = (
    supply, loss, stress, tagging,
    Access(pool=productive).named("pol_i_elongating_access"),
    Access(pool=stalled).named("pol_i_stalled_access"),
)
# Synthetic donor stock for one initial cohort of Pol I, no previous stalls.
start: dict[Stock, Quantity] = {
    fbxl14: 0.5 * U, active: 1 * U, stalled: 0 * U, retired: 0 * U, donor: 1 * U, tagged: 0 * U,
}
