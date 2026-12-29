"""CORUM 6533, PMID 22863007. DZIP1 associates with IFT88
at the basal body and supports recruitment of transport machinery.
Retain basal assembly from available free IFT88. Compare early
IFT-B launch and PCM1 coat delivery at matched IFT88 supply with
different Rab extraction demands on DZIP1. Count one IFT88 in each
captured, completed B1 and derived B particle. Return DZIP1 on
handoff so that it stays outside the train.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_dzip1 import adaptor
from runs.contributions.l01_ift88 import ift88, complement
from runs.contributions.l08_iftb import b1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentriolarIFT88(Component):
    source = (
        "Assume a single accessible IFT88 per mobile DZIP1 and "
        "stable capture until the IFT52 complement arrives. Borrow "
        "1/(U T) from B1 completion and assume twofold effective "
        "association after localization. Order and gain are provisional."
    )
    recruiter: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    join = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * recruiter * cargo,
                    per_cycle=[move(1, cargo, held), spend(1, recruiter)])
    complete = cycle(rate=join * held * core,
                     per_cycle=[move(1, held, ready), form(1, recruiter), spend(1, core)],
                     publish_extent=True)


held = cell.stock(cytosol, "centriole_dzip1_ift88", U)
parts: tuple[Component, ...] = (
    CentriolarIFT88(recruiter=adaptor, cargo=ift88, held=held, core=complement, ready=b1),
    Access(pool=complement).named("ift88_core_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
