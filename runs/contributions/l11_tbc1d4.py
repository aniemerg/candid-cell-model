"""Muscle-like pulse after AKT2 marking. Compare GLUT4 delivery and
SHOC2 assembly at matched exposed IRAP-AS160 with and without PP1
association. Count an IRAP and AS160 in both new states and one PP1
during capture. Count six phosphates in captured and four in residual.
Use l11_as160.erase = 0 for isolated PP1-driven recovery, otherwise
the unresolved route competes for the same exposed substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_as160 import marked, local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TbcRecovery(Component):
    source = (
        "O60343 PMC5001182 PP1-alpha association and regulation of "
        "AS160 S588/T642 dephosphorylation in muscle. Assume accessible "
        "human PPP1CA with permissive targeting cofactors and two "
        "transfers per encounter. Withhold Rab access during capture "
        "and until residual marks clear, omit partial rephosphorylation. "
        "Borrow AS160 binding 1/(U T), release and effective reset "
        "0.5/T. Hydrolysis uses buffered water. Hepatocyte total 33000 "
        "copies (PMID 35579278 EV2 Tab3 row 2435) cannot set muscle "
        "IRAP occupancy. Free PP1 turnover remains with SHOC2."
    )
    enzyme: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * exposed * enzyme,
                    per_cycle=[move(1, exposed, complex), spend(1, enzyme)])
    abort = cycle(rate=release * complex, per_cycle=[move(1, complex, exposed), form(1, enzyme)])
    remove = cycle(rate=turnover * complex,
                   per_cycle=[move(1, complex, partial), form(1, enzyme), form(2, pi)], publish_extent=True)
    finish = cycle(rate=turnover * partial * enzyme / (1 * U),
                   per_cycle=[move(1, partial, restored), form(4, pi)])


held = cell.stock(cytosol, "ppp1ca_irap_as160_6p", U)
partial = cell.stock(cytosol, "irap_as160_residual_4p", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("ppp1ca_tbc1d4_access"),
    TbcRecovery(enzyme=ppp1ca, exposed=marked, complex=held, partial=partial, restored=local, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {held: 0 * U, partial: 0 * U}
