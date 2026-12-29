"""R-HSA-9908007, PMID 31159305 HEK293T. SEM1 contacts PSMD3
and enables association with PSMD6. Count one each in LP3 and
subsequent LP2. Use only free cytosolic SEM1 outside the nuclear
TREX-2 cohort. Match the former 0.5 U LP2 input with equal amounts
of each constituent, without supplementing the assembled supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_psmg3 import lp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LidAssociation(Component):
    source = (
        "Assume committed 1:1 assembly steps at the Rpn12 "
        "1/(U T) encounter scale. No intermediate turnover "
        "during the finite core assembly comparison."
    )
    scaffold: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * scaffold * partner,
                 per_cycle=[move(1, scaffold, product), spend(1, partner)], publish_extent=True)


class EarlyLid(Component):
    source = (
        "R-HSA-9907998, PMID 31159305. HEK293T PSMD7/12/13 "
        "association can precede PSMD14. Choose that branch, "
        "lumping trimerization at 1 T unit inputs to avoid "
        "asserting a specific dimer order."
    )
    rpn8: Stock = reads_amount(U)
    rpn5: Stock = reads_amount(U)
    rpn9: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    form_trimer = cycle(rate=assembly * rpn8 * rpn5 * rpn9,
                        per_cycle=[move(1, rpn8, trimer), spend(1, rpn5), spend(1, rpn9)])


psmd7, psmd12, psmd13, psmd14, psmd11 = (
    cell.stock(cytosol, f"free_psmd{i}", U) for i in (7, 12, 13, 14, 11)
)
trimer = cell.stock(cytosol, "psmd7_12_13", U)
tetramer = cell.stock(cytosol, "psmd7_12_13_14", U)
psmd3, sem1, psmd6, pair, lp3, module1 = (
    cell.stock(cytosol, name, U) for name in (
        "free_psmd3", "proteasome_available_sem1", "free_psmd6",
        "psmd3_sem1", "proteasome_lp3", "proteasome_lid_module1",
    )
)
parts: tuple[Component, ...] = (
    EarlyLid(rpn8=psmd7, rpn5=psmd12, rpn9=psmd13, trimer=trimer),
    LidAssociation(scaffold=trimer, partner=psmd14, product=tetramer).named("add_rpn11"),
    LidAssociation(scaffold=tetramer, partner=psmd11, product=module1).named("add_rpn6"),
    LidAssociation(scaffold=psmd3, partner=sem1, product=pair).named("psmd3_sem1_binding"),
    LidAssociation(scaffold=pair, partner=psmd6, product=lp3).named("finish_lp3"),
    LidAssociation(scaffold=lp3, partner=module1, product=lp2).named("finish_lp2"),
)
start: dict[Stock, Quantity] = {
    psmd3: 0.5 * U, sem1: 0.5 * U, psmd6: 0.5 * U, module1: 0 * U,
    **{s: 0.5 * U for s in (psmd7, psmd12, psmd13, psmd14, psmd11)},
    trimer: 0 * U, tetramer: 0 * U,
    pair: 0 * U, lp3: 0 * U,
}
