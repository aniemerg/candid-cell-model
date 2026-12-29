"""An illustrative FXYD6-positive surface pump draws on the common ATP pool.

As in l11_lat2, outside stocks index a finite adjacent bath under the cytosol
interface. Assume equal effective volumes, so amount ratios proxy gradients.
No voltage calculation, reverse transport, proton current or passive leak.
Use initially equal sides to make separation visible. Track cytosolic Pi
released here, starting with no prior release, not total cellular phosphate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumPotassiumPump(Component):
    source = (
        "R03 CPX-8144 Description, P05023/P05026/Q9H0Q3 (ECO:0005546, paralogy). "
        "Three Na out and two K in per ATP. JGP doi:10.1085/jgp.202012660 "
        "reports ~50% higher human alpha1 beta1 turnover with FXYD6 at -80 mV "
        "and 4.5 mM external K in oocytes. Borrow only this gain at matched "
        "surface abundance. Surface expression is independently variable. "
        "Assume linear donor dependence and a synthetic reference rate giving "
        "0.1 U/T at 3 U Na, 2 U K, 1 U ATP and 1 U unmodulated pump."
    )
    active: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    k_i: Stock = reads_amount(U)
    k_o: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reference = parameter((1 / 60) / (U * U * U * T), nonnegative=True)
    gain = parameter(1.5, nonnegative=True)
    transport = cycle(
        rate=reference * gain * active * na_i * k_o * atp,
        per_cycle=[spend(3, na_i), form(3, na_o), spend(2, k_o), form(2, k_i),
                   spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


class IonAccess(Component):
    source = "Share each side's finite ion stock. Assume at most one pool per T."
    ion: Stock = reads_amount(U)
    capacity = parameter(1 / T, nonnegative=True)
    allocation = share(ion, capacity=capacity * ion, grant=proportional)


sodium_in = cell.stock(cytosol, "sodium", U)
sodium_out = cell.stock(cytosol, "sodium_outside", U)
potassium_in = cell.stock(cytosol, "potassium", U)
potassium_out = cell.stock(cytosol, "potassium_outside", U)
phosphate_c = cell.stock(cytosol, "phosphate", U)
active = cell.stock(cytosol, "surface_atp1a1_atp1b1_fxyd6", U)
pump = SodiumPotassiumPump(
    active=active, na_i=sodium_in, na_o=sodium_out, k_i=potassium_in, k_o=potassium_out,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
supply = synthesis(
    active, 0.1 * U / T, source="Assume effective production, assembly and surface insertion.",
)
loss = degradation(
    active, 0.1 / T, source="Assume 10 T mean residence before irreversible retirement.",
)
ions = (sodium_in, sodium_out, potassium_in, potassium_out)
parts: tuple[Component, ...] = (
    pump, supply, loss, *(IonAccess(ion=x).named("access_" + x.key.split(".")[-1]) for x in ions),
)
start: dict[Stock, Quantity] = {
    sodium_in: 3 * U, sodium_out: 3 * U, potassium_in: 2 * U, potassium_out: 2 * U,
    active: 1 * U, phosphate_c: 0 * U,
}
