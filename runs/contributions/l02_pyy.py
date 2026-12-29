"""A selected intestinal secretory cohort exported through l11_copii.

P10082 GO:0005184 and 156372 (IDA, form PRO_0000025385).
PMC6384237 discusses DPP4 processing of PYY. Resolve only a route
releasing PYY(1-36) before surface cleavage to PYY(3-36). This does
not exclude pre-release processing in other cohorts. Cargo labels
distinguish lumen and external boundary from soluble cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PyyProcessing(Component):
    source = (
        "Pool granule sorting, cleavage and amidation into a 1 T delay "
        "with constitutive machinery implicit. Assume 2 T residence as "
        "in shared cargo dispatch. Assume 1/T truncation at unit DPP4. "
        "Count one released dipeptide per conversion, no plasma clearance."
    )
    precursor: Stock = reads_amount(U)
    packaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    secretion = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    pack = flow(source=precursor, target=packaged, rate=maturation * precursor)
    release = flow(source=packaged, target=released, rate=secretion * packaged, publish_total=True)
    cleave = cycle(rate=activity * enzyme * released,
                   per_cycle=[move(1, released, short), form(1, fragment)])


er, loaded, outbound, golgi, packaged, released, short, fragment = (
    cell.stock(cytosol, "pyy_" + name, U) for name in
    ("er", "copii", "outbound", "golgi", "granule", "outside_1_36", "outside_3_36", "dipeptide")
)
enzyme = cell.stock(cytosol, "active_surface_dpp4", U)
export = coat.Budding(cargo=er, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("propyy_export")
route = PyyProcessing(precursor=golgi, packaged=packaged, released=released, enzyme=enzyme,
                      short=short, fragment=fragment)
supply = synthesis(enzyme, 0.1 * U / T, source="Assume balanced delivery at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Illustrative 10 T surface lifetime.")
parts: tuple[Component, ...] = (export, route, supply, loss)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, er: 0 * U, loaded: 0 * U, outbound: 0 * U, golgi: 0 * U,
    packaged: 0 * U, released: 0 * U, short: 0 * U, fragment: 0 * U,
}
