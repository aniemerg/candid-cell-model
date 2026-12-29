"""P78508 RHEA:29463. Basolateral Kir4.1 in a renal pulse.
doi:10.1152/ajpcell.00479.2002 summarizes a shift in inhibitory pKa
from about 6.0 to 7.4 upon Kir5.1 incorporation. Borrow a 25-fold
proton sensitivity ratio (10**1.4) and assume a 2:2 heteromer. The
shared proton stock proxies activity and does not give absolute pH.

At fixed Kir4.1 vary Kir5.1 and compare bath K available to the Na/K
pump, with identical proton input. Count four Kir4.1 per homomer and
two per mixed channel. No renewal during this short assembly pulse.
K exchange preserves the two-pool amount.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RenalKir(Component):
    source = (
        "Assume direct commitment at one channel per T at one complete "
        "set of chains. Use 1 U proton midpoint for mixed channels as "
        "in Kir2.3. Equal volumes and zero voltage with borrowed Kir7.1 "
        "permeability and 50% residual outward transfer."
    )
    four: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    homo: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.25 / T, nonnegative=True)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    single = cycle(rate=assembly * four, per_cycle=[spend(4, four), form(1, homo)])
    pair = cycle(rate=pairing * four * five,
                 per_cycle=[spend(2, four), spend(2, five), form(1, mixed)])
    _available = homo / (1 + protons / (25 * U)) + mixed / (1 + protons / (1 * U))
    _rate = permeability * _available
    enter = flow(source=outside, target=inside, rate=_rate * downhill.of(outside, inside),
                 publish_total=True)
    leave = flow(source=inside, target=outside, rate=0.5 * _rate * downhill.of(inside, outside),
                 publish_total=True)


four = cell.stock(cytosol, "available_kcnj10", U)
five = cell.stock(cytosol, "available_kcnj16", U)
homo = cell.stock(cytosol, "basolateral_kir41", U)
mixed = cell.stock(cytosol, "basolateral_kir41_kir51", U)
route = RenalKir(four=four, five=five, homo=homo, mixed=mixed, protons=h_in,
                 inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {four: 0 * U, five: 0 * U, homo: 0 * U, mixed: 0 * U}
