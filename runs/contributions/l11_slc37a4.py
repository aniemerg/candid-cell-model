"""Restore the reverse leg missing from the MINPP1 inward-pulse limit.

At matched ER ADPGK input, vary cytosolic Pi. Compare H6PD substrate
and cytosolic G6P recovery. Subtract this extent from the original
G6PT import to count net exchange. One phosphate stays on each side.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import g6pt, pi
from runs.contributions.l10_adpgk import g6p as lumen
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_nak import phosphate_c


class G6ptReturn(Component):
    source = (
        "O43826 RHEA:71535 PMID 18337460 proteoliposome phosphate "
        "and G6P transport. Assume reversible 1:1 antiport with equal "
        "reference volumes and symmetric dilute rates, matching "
        "l06_minpp1 forward 1/(U² T). Its carrier turnover, inward "
        "transport and phosphatase are retained. Set reverse coefficient "
        "to zero for the original short inward approximation."
    )
    carrier: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    cyt_pi: Stock = reads_amount(U)
    er_pi: Stock = reads_amount(U)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    export = cycle(rate=transport * carrier * inside * cyt_pi,
                   per_cycle=[move(1, inside, outside), move(1, cyt_pi, er_pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    G6ptReturn(carrier=g6pt, inside=lumen, outside=g6p, cyt_pi=phosphate_c, er_pi=pi),
)
start: dict[Stock, Quantity] = {}
