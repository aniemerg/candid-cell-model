"""Supplement local BET1 priming with a finite preassembled ER pool.
Compare passage of post-COPII cargo at equal SEC22B with extra Q sets.
Count one each of BET1, STX5 and GOSR2 in ER, loaded and released Q
and in complete sets. Loaded also retains SAR1A-GTP and one coat slot.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import q
from runs.contributions.l11_copii import free
from runs.contributions.l11_sar1a import active, resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class QSetSorting(Component):
    source = (
        "O94855 PMID 18843296 and PMID 27413010 Sec24C/D sorting of "
        "preassembled early Q-SNAREs. Transfer C recognition to D, "
        "one exchangeable SEC24D per compatible coat slot, SEC23 "
        "permissive. Exclude SEC22B until uncoating. Borrow SAR1A "
        "0.9/T capture at unit inputs and 1.6/T GAP-assisted release "
        "with rapid entry into pairing pool. Assume stable SEC24D "
        "returned with coat, water buffered. Hepatocyte totals cannot "
        "calibrate free paralog fraction."
    )
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(0.9 / (U * U * U * T), nonnegative=True)
    release = parameter(1.6 / T, nonnegative=True)
    package = cycle(rate=association * adaptor * coat * active * er,
                    per_cycle=[move(1, er, loaded), spend(1, adaptor), spend(1, coat), spend(1, active)])
    uncoat = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, accessible), form(1, adaptor), form(1, coat),
                              form(1, resting), form(1, pi)], publish_extent=True)


adaptor, er, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_sec24d", "er_stx5_gosr2_bet1", "copii_sec24d_sar1a_stx5_gosr2_bet1",
    )
)
parts: tuple[Component, ...] = (
    QSetSorting(adaptor=adaptor, coat=free, active=active, resting=resting, er=er,
                loaded=loaded, accessible=q, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
