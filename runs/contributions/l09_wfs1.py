"""WFS1 bridges ER client recognition and shared HRD1 delivery."""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l09_erad import active, extracted
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WFS1Recruitment(Component):
    source = (
        "O76024, PMC2827948 in rodent and human cells. WFS1 "
        "recruits ER ATF6 to HRD1 and stabilizes HRD1. Assume "
        "one of each, with protected HRD1 while engaged. Use "
        "DERL2 association 1/(U² T) and 2 T escape. Pool extraction "
        "with transfer of one cytosolic donor package over 1 T "
        "at unit donor. Exclude cleaved nuclear ATF6."
    )
    receptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * receptor * ligase * client,
                    per_cycle=[move(1, client, held), spend(1, receptor), spend(1, ligase)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, client), form(1, receptor), form(1, ligase)])
    transfer = cycle(rate=turnover * held * package,
                     per_cycle=[move(1, held, product), spend(1, package),
                                form(1, receptor), form(1, ligase)], publish_extent=True)


wfs1 = cell.stock(cytosol, "er_wfs1", U)
atf6 = cell.stock(cytosol, "er_full_length_atf6", U)
held = cell.stock(cytosol, "er_wfs1_atf6_hrd1", U)
parts: tuple[Component, ...] = (
    WFS1Recruitment(receptor=wfs1, ligase=active, client=atf6, held=held,
                    package=donor, product=extracted),
    p.Access(pool=held).named("wfs1_atf6_access"),
)
start: dict[Stock, Quantity] = {wfs1: 0 * U, atf6: 0 * U, held: 0 * U}
