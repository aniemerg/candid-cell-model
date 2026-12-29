"""Compare early ZC3H13 demand and WMM methylation at fixed WTAP
and variable nuclear HAKAI. Use the supplemental WTAP cohort. Replace
equivalent preassembled l04_zc3h13 scaffold input in comparisons.
A supplemented scaffold holds two WTAP, one VIRMA, one HAKAI unit
and one METTL3:14 pair, counted through completion and existing loss.
Keep the junctional CBLL1 dimer cohort separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_wtap import scaffold, catalytic
from runs.contributions.l04_zc3h13 import scaffold as ready
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class HakaiAssembly(Component):
    source = (
        "doi:10.1038/s41422-022-00725-8 human writer organization "
        "and doi:10.1038/s41467-021-23892-5 fly MACOM stabilization. "
        "Test a HAKAI-associated assembly order before ZC3H13 entry. "
        "Use one effective HAKAI binding unit with unresolved copy "
        "number. No E3 chemistry or binary WTAP contact required. "
        "Assume stable capture at 1 T per unit partner as in l04_wtap."
    )
    accessory: Stock = reads_amount(U)
    hakai: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * accessory * hakai,
                    per_cycle=[move(1, accessory, held), spend(1, hakai)])
    assemble = cycle(rate=encounter * held * pair,
                     per_cycle=[move(1, held, ready), spend(1, pair)], publish_extent=True)


hakai = cell.stock(nucleus, "nuclear_hakai_units", U)
held = cell.stock(nucleus, "hakai_wtap_virma_before_mettl", U)
parts: tuple[Component, ...] = (
    Access(pool=scaffold).named("wtap_virma_partition"),
    Access(pool=catalytic).named("mettl3_14_partition"),
    HakaiAssembly(accessory=scaffold, hakai=hakai, held=held, pair=catalytic, ready=ready),
)
start: dict[Stock, Quantity] = {hakai: 0 * U, held: 0 * U}
