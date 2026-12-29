"""Compare identical pre-opened PIEZO1 cohorts with varied bath calcium.

Follow potassium return via Na/K pump and cytosolic calcium entry. Each
ion retains its own two-sided total. No required cotransport, membrane
force, geometry, voltage solution or whole-cell current prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PiezoOne(Component):
    source = (
        "Q92508 RHEA:29463. PMID 25955826 human PIEZO1 monovalent "
        "conductances 35–55 pS at -100 mV and divalent attenuation "
        "of potassium passage. Borrow comparable scales only. Select "
        "a different fixed drive with outward K and inward Na and Ca. "
        "Assume 1 U bath calcium halves K passage, slower divalent "
        "entry and PIEZO2 4/T adaptation with no reopening. Buffer Mg."
    )
    opened: Stock = reads_amount(U)
    refractory: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    closure = parameter(4 / T, nonnegative=True)
    monovalent = parameter(1 / (U * T), nonnegative=True)
    divalent = parameter(0.2 / (U * T), nonnegative=True)
    inhibition = parameter(1 / U, nonnegative=True)
    adapt = flow(source=opened, target=refractory, rate=closure * opened)
    potassium = flow(source=ki, target=ko, rate=monovalent * opened * ki / (1 + inhibition * co),
                     publish_total=True)
    sodium = flow(source=no, target=ni, rate=monovalent * opened * no, publish_total=True)
    calcium = flow(source=co, target=ci, rate=divalent * opened * co, publish_total=True)


opened = cell.stock(cytosol, "surface_piezo1_open", U)
refractory = cell.stock(cytosol, "surface_piezo1_refractory", U)
route = PiezoOne(opened=opened, refractory=refractory, ni=sodium_in, no=sodium_out,
                 ki=potassium_in, ko=potassium_out, ci=calcium, co=bath)
supply = synthesis(opened, 0 * U / T, source="Only initially opened assemblies participate.")
loss = degradation(refractory, 0.1 / T, source="Assume 10 T retirement time following closure.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {opened: 0 * U, refractory: 0 * U}
