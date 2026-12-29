"""Erythrocyte pulse. Compare mobile band 3 and free ANK1 at fixed
spectrin availability. Count one ANK1 and one EPB42 in all three
new states, with two, four and six SLC4A1 respectively. The existing
anchored state contributes the first SLC4A1. No new anion flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ank1 import mobile, anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProteinFourTwo(Component):
    source = (
        "PMID 35835865 human erythrocyte cryo-EM, one protein 4.2 "
        "with three band 3 dimers in the full cohort. Assume stepwise "
        "reservation, Rh and glycophorin partners permissive. Count "
        "monomer equivalents without modeling physical dimerization. "
        "Borrow ANK1 unit capture and 0.2/T release for each step."
    )
    adaptor: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    band: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    add_pair = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    dock = cycle(rate=bind * contact * adaptor * band,
                 per_cycle=[move(1, contact, first), spend(1, adaptor), spend(1, band)])
    leave = cycle(rate=off * first,
                  per_cycle=[move(1, first, contact), form(1, adaptor), form(1, band)])
    expand = cycle(rate=add_pair * first * (band / 2),
                   per_cycle=[move(1, first, second), spend(2, band)])
    shrink = cycle(rate=off * second, per_cycle=[move(1, second, first), form(2, band)])
    finish = cycle(rate=add_pair * second * (band / 2),
                   per_cycle=[move(1, second, full), spend(2, band)], publish_extent=True)
    release = cycle(rate=off * full, per_cycle=[move(1, full, second), form(2, band)])


free, first, second, full = states = tuple(cell.stock(cytosol, name, U) for name in
    ("membrane_epb42", "ank1_epb42_band3_2", "ank1_epb42_band3_4", "ank1_epb42_band3_6"))
parts: tuple[Component, ...] = (
    ProteinFourTwo(adaptor=free, contact=anchored, band=mobile, first=first, second=second, full=full),
    *(Access(pool=s).named("epb42_access_" + str(i)) for i, s in enumerate((anchored, mobile, first, second))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
