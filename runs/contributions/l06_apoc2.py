"""P02655. Use an optional finite cofactor pulse in place of the
permissive l02_lpl cohort. Do not supply the same enzyme twice.
Compare FATP4 trapping at fixed triolein and increasing APOC2.
Keep binding separate from turnover. One APOC2 per occupied LPL
is returned upon dissociation or unfolding. Each complete substrate
pass retains monoolein plus two free oleates. Buffer water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l02_lpl as ref
from runs.contributions.l10_apoa5 import trimer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CofactorActivation(Component):
    source = (
        "PMC10160976 APOC2 activation and stabilization of LPL. "
        "Assume rapid particle access, unit association and 2 T dwell. "
        "Ignore residual unoccupied hydrolysis. Borrow l02_lpl "
        "permissive rate and 1 U triolein midpoint (PMID 2663075). "
        "Assume half basal and ANGPTL4 unfolding while occupied, "
        "unchanged ANGPTL3/8 component. Closed short exposure, "
        "retain unfolded clearance from l02_lpl."
    )
    cofactor: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.05 / T, nonnegative=True)
    induced = parameter(0.5 / (U * T), nonnegative=True)
    protection = parameter(0.5, within=(0, 1))
    turnover = parameter(2 / T, nonnegative=True)
    _hazard = basal + induced * fragment
    bind = cycle(rate=capture * cofactor * waiting,
                 per_cycle=[move(1, waiting, occupied), spend(1, cofactor)])
    leave = cycle(rate=escape * occupied,
                  per_cycle=[move(1, occupied, waiting), form(1, cofactor)])
    unfold = flow(source=waiting, target=inactive, rate=(_hazard + induced * trimer) * waiting)
    lose = cycle(rate=((1 - protection) * _hazard + induced * trimer) * occupied,
                 per_cycle=[move(1, occupied, inactive), form(1, cofactor)])
    cut = cycle(rate=turnover * occupied * lipid / (1 * U + lipid),
                per_cycle=[move(1, lipid, remaining), form(2, fatty)], publish_extent=True)


free, waiting, occupied = states = tuple(cell.stock(cytosol, name, U) for name in (
    "outside_apoc2", "outside_unlicensed_lpl", "outside_apoc2_lpl",
))
parts: tuple[Component, ...] = (
    CofactorActivation(cofactor=free, waiting=waiting, occupied=occupied, inactive=ref.inactive,
                       fragment=ref.nterm, trimer=trimer, lipid=ref.triolein,
                       remaining=ref.monoolein, fatty=ref.outside),
    Access(pool=ref.triolein).named("outside_triolein_access"),
    # LPL licensing here and the HDL reservoir in l08_hdl_apoc both draw free apoC-II.
    Access(pool=free).named("outside_apoc2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
