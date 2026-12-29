"""Supply the two trimers and Muted, then vary BLOS3 at fixed
filament and attached tubules. Compare pigment-route capture and
WASH detachment. Each complete scaffold retains one of all eight
chains. Each partial contains its trimer plus one partner. Preserve
the original stable preassembled pulse when no precursors are present.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_bloc1 import bloc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldCompletion(Component):
    source = (
        "R-HSA-429815. Use CPX-1910 and PMID 22203680 biochemical "
        "assembly for stoichiometry. Count the two observed 1:1:1 "
        "trimers and one each of Muted and BLOS3. Exclude associated "
        "NAPA and TXNDC5 from the core, so hepatocyte totals for "
        "those proteins cannot set scaffold abundance. Hypothesize "
        "two parallel additions followed by joining, without requiring "
        "direct contacts. Treat assembly as stable over the short "
        "l08_bloc1 pulse. Use 1 T encounter at unit input as for "
        "the downstream membrane transit."
    )
    pallidin: Stock = reads_amount(U)
    dysbindin: Stock = reads_amount(U)
    muted: Stock = reads_amount(U)
    blos3: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    octamer: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    assemble = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=recruit * pallidin * muted,
                  per_cycle=[move(1, pallidin, left), spend(1, muted)])
    second = cycle(rate=recruit * dysbindin * blos3,
                   per_cycle=[move(1, dysbindin, right), spend(1, blos3)])
    join = cycle(rate=assemble * left * right,
                 per_cycle=[move(1, left, octamer), spend(1, right)], publish_extent=True)


pallidin, dysbindin, muted, blos3, left, right = (
    cell.stock(cytosol, name, U) for name in (
        "pallidin_cappuccino_blos1", "dysbindin_snapin_blos2", "available_muted",
        "available_blos3", "pallidin_trimer_muted", "dysbindin_trimer_blos3",
    )
)
parts: tuple[Component, ...] = (
    ScaffoldCompletion(pallidin=pallidin, dysbindin=dysbindin, muted=muted, blos3=blos3,
                       left=left, right=right, octamer=bloc),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pallidin, dysbindin, muted, blos3, left, right)}
