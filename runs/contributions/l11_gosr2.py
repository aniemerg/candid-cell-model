"""Vary free ER membrin at matched BET1, cycling STX5, SEC24D
and Golgi partners. Follow early cargo arrival and YKT6-dependent
assembly. Count one STX5 per new Q set in either branch. Only ER
sets contain GOSR2 and BET1. Include uncoated early sets and lumped
STX5-GOSR2 partners after dissociation. Existing ready stocks represent
separate initial material.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_bet1 import free
from runs.contributions.l11_sec24d import er
from runs.contributions.l11_ykt6 import qset
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SyntaxinChoice(Component):
    source = (
        "O14653 PMID 11035026 purified mammalian cooperative assembly "
        "of STX5, membrin and BET1. R-HSA-5694446 early secretory "
        "sorting. Assume the added STX5 cohort exchanges rapidly between "
        "ER and Golgi until assigned to one route. Alternative Golgi "
        "partners are one GOSR1 and one BET1L per l11_ykt6 set. "
        "Borrow 1 T encounters at unit inputs from BET1. No stable "
        "STX5-membrin intermediate assumed before SEC24D loading."
    )
    qa: Stock = reads_amount(U)
    qb: Stock = reads_amount(U)
    qc: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    reserve = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=assemble * qa * qb * qc,
                  per_cycle=[move(1, qa, early), spend(1, qb), spend(1, qc)], publish_extent=True)
    assign = cycle(rate=reserve * qa * alternate,
                   per_cycle=[move(1, qa, golgi), spend(1, alternate)], publish_extent=True)


syntaxin = cell.stock(cytosol, "cycling_stx5", U)
membrin = cell.stock(cytosol, "er_free_gosr2", U)
other = cell.stock(cytosol, "golgi_gosr1_bet1l_allotments", U)
parts: tuple[Component, ...] = (
    SyntaxinChoice(qa=syntaxin, qb=membrin, qc=free, alternate=other, early=er, golgi=qset),
    Access(pool=syntaxin).named("cycling_stx5_access"),
    Access(pool=membrin).named("er_gosr2_access"),
    synthesis(membrin, 0 * U / T, source="Optional ER-delivered membrin pulse."),
    degradation(membrin, 0.05 / T, source="Assume 20 T free residence. Total hepatocyte "
                "70.949 and 68.731 h (PMID 29449567 Data 2 row 1858) do not set T or assembly state."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (syntaxin, membrin, other)}
