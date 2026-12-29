"""Compare WIPI2 recruitment at fixed early patch formation with and
without Jumpy. Return one PI and one client for each lost PI3P patch.
One soluble phosphate is recovered. Avoid acting on incorporated
lipids, free ER PI3P or endosomal bisphosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_pi3p import waiting, pi
from runs.contributions.l09_ulk import client
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyPatchRecycling(Component):
    source = (
        "Q8NCE2 PMID 17008356 PI3P phosphatase. PMID 19590496 "
        "localizes Jumpy to early autophagic membranes and links it "
        "to WIPI1 recruitment. Assume exposed PI3P before WIPI2 "
        "docking and reversible client association dependent on the "
        "mark. Client release and PI reuse are hypotheses. Buffer "
        "water, borrow l11_tpte2 unit-stock hydrolysis scale."
    )
    enzyme: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    clear = cycle(
        rate=activity * enzyme * patch,
        per_cycle=[spend(1, patch), form(1, lipid), form(1, cargo), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "patch_accessible_mtmr14", U)
route = EarlyPatchRecycling(enzyme=active, patch=waiting, lipid=pi, cargo=client,
                            phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Only preloaded patch-accessible Jumpy."),
    degradation(active, 0.1 / T, source="Assume 10 T persistence relative to patch turnover."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
