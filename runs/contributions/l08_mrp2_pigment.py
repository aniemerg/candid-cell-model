"""MAR01895. Route ER product through the canalicular MRP2
cohort. Use cytosolic ATP as for thyroid conjugate export and lump
ER exit into rapid access at the cytosolic face. PMID 10421658,
recombinant human MRP2 vesicles, reports 183 and 104 pmol/min/mg
protein at 0.5 µM mono- and diglucuronide respectively. Borrow
their ratio for dilute substrate slopes, with no absolute time fit.

Compare second UGT1A1 transfer and ER UDP-glucuronate use as
radixin retention increases. Each monoester delivered to bile
escapes the second step. Count one pigment per ester and two
glucuronates per diester, including both canalicular products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_bilirubin import di, mono
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rdx_abcc2 import active, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BiliaryPigment(Component):
    source = (
        "Borrow 1/(U² T) diester slope from T4-glucuronide at low "
        "combined occupancy. Assume one ATP per exported ester "
        "irrespective of glucuronide count. Buffer H+ and water."
    )
    retained: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _rate = activity * retained * fuel
    export_mono = cycle(rate=_rate * first * (183 / 104),
                        per_cycle=[move(1, first, single), move(1, fuel, spent), form(1, pi)],
                        publish_extent=True)
    export_di = cycle(rate=_rate * second,
                      per_cycle=[move(1, second, double), move(1, fuel, spent), form(1, pi)],
                      publish_extent=True)


single = cell.stock(cytosol, "bile_bilirubin_monoglucuronide", U)
double = cell.stock(cytosol, "bile_bilirubin_diglucuronide", U)
parts: tuple[Component, ...] = (
    BiliaryPigment(retained=active, first=mono, second=di, single=single, double=double,
                   fuel=atp_c, spent=adp_c, pi=phosphate_c),
    Access(pool=mono).named("bilirubin_monoester_access"),
)
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
