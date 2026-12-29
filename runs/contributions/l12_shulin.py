"""Reactome R-HSA-9993537 cytosolic packaging before l01_dnaaf9.
Use the human respiratory distal pair DNAH5 and DNAH9 (PMC6952885),
excluding the DNAH11 alternative. Count one DNAI1/DNAI2 pair. Add the
light-chain set in l12_dnal1. Assume folding factors permissive.
PMID 33632841 supports Shulin locking a preassembled outer arm in
a nonmotile state in ciliates. Borrow that state for human DNAAF9
as in l01_dnaaf9, doi:10.1038/s41594-025-01680-9.

Compare distal delivery and register use with variable DNAAF9 at
fixed chain supply. Each complete arm contains one of each heavy
chain and one accessory set. Each packaging consumes a free DNAAF9,
subsequently in packed, arrived or ARL3-bound spent form.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dnaaf9 import packed
from runs.contributions.l12_dnai1 import pair as accessory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DistalPackaging(Component):
    source = __doc__
    h5: Stock = reads_amount(U)
    h9: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    shulin: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    # Lump completion without inferring order. Assume 1 T per step
    # at unit input, twice as fast as subsequent IFT transit.
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    clamp = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(shulin, capacity=limit * shulin, grant=proportional)
    combine = cycle(rate=assembly * h5 * h9 * accessory,
                    per_cycle=[spend(1, h5), spend(1, h9), spend(1, accessory), form(1, core)],
                    publish_extent=True)
    lock = cycle(rate=clamp * arm * shulin,
                 per_cycle=[move(1, arm, package), spend(1, shulin)], publish_extent=True)


h5, h9, core, arm, shulin = (
    cell.stock(cytosol, name, U) for name in (
        "folded_dnah5", "folded_dnah9", "distal_outer_arm_core", "distal_outer_arm", "free_dnaaf9",
    )
)
parts: tuple[Component, ...] = (
    DistalPackaging(h5=h5, h9=h9, accessory=accessory, core=core, arm=arm, shulin=shulin, package=packed),
    synthesis(shulin, 0 * U / T, source="Optional airway ciliation pulse."),
    degradation(shulin, 0.05 / T, source="Assume free lifetime tenfold transport time."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (h5, h9, core, arm, shulin)}
