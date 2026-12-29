"""Q9H8W4. PMIDs 19995552 and 22816767 support Phafin2,
PI3P, Rab5-dependent early endosome fusion and EGFR turnover.
Use an effective gain in cargo access to Hrs and TRAK1 after
fusion, without assigning a physical interaction or consuming
Rab5. Compare luminal EGFR and lipid available for SNX4. Count
one PI3P per recruited site and one EGFR in the shared complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_mcc import early as rab5
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_inpp4a import product
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.contributions.l12_trak1 import early, hrs, trak, bound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhafinRecruitment(InhibitorBinding):
    source = (
        "Assume a single accessible FYVE contact with illustrative "
        "1/(U T) capture and 2 T residence. Lipid returns intact."
    )


class FusionAccess(Component):
    source = (
        "Lump fusion with additional encounters, bounded by "
        "l12_trak1 baseline capture. Assume 1 U midpoints for "
        "Rab5-positive patches and membrane-bound Phafin2."
    )
    membrane: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(
        rate=encounter * cargo * reader * partner * membrane / (1 * U + membrane)
             * effector / (1 * U + effector),
        per_cycle=[move(1, cargo, captured), spend(1, reader), spend(1, partner)],
        publish_extent=True,
    )


mobile = cell.stock(cytosol, "available_plekhf2", U)
held = cell.stock(cytosol, "early_endosomal_plekhf2_pi3p", U)
parts: tuple[Component, ...] = (
    PhafinRecruitment(inhibitor=mobile, partner=product, bound=held),
    FusionAccess(membrane=rab5, effector=held, cargo=early, reader=hrs, partner=trak, captured=bound),
    Access(pool=trak).named("endosomal_trak1_access"),
    Access(pool=mobile).named("plekhf2_access"),
    synthesis(mobile, 0 * U / T, source="Optional soluble effector pulse."),
    degradation(mobile, 0.05 / T, source="Borrow INPP4A 20 T lifetime for free Phafin2."),
)
start: dict[Stock, Quantity] = {mobile: 0 * U, held: 0 * U}
