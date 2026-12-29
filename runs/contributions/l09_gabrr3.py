"""Optional rho3 homomer in the l05_gabaa bath and KCC2 scenario.

R03 A8MPY1 GO:0022851. Rat rho3 expressed in oocytes (PMID 9004277)
gave EC50 7.5 micromolar, Hill slope 1.6. Borrow only the slope for
a human sensitivity case. Set half opening to 1 U free GABA as in the
other receptors. With x = ligand / 1 U, unconstrained equilibrium
weights 1, 2x/3, 5x²/3 give half opening at x=1 and local log-odds
slope 2 - 2/5. Two occupied sites are effective, not a count from data.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Homomer(Component):
    source = (
        "UniProt A8MPY1 pentamer by similarity. Assume folded subunits "
        "form stable rings at 1/T per complete set prior to shared transport."
    )
    subunit: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    assembly = parameter(1 / T, nonnegative=True)
    build = cycle(rate=assembly * subunit / 5,
                  per_cycle=[spend(5, subunit), form(1, ring)])


class RhoGate(Component):
    source = (
        "PMID 9004277. Assume 2 T dissociation times. Borrow symmetric "
        "chloride passage from l05_gabaa at equal effective volumes and "
        "zero voltage. No desensitization or voltage prediction."
    )
    shut: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    first = parameter((1 / 3) / (U * T), nonnegative=True)
    second = parameter(1.25 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=first * shut * ligand,
                 per_cycle=[spend(1, shut), spend(1, ligand), form(1, single)])
    unbind = cycle(rate=release * single,
                   per_cycle=[spend(1, single), form(1, shut), form(1, ligand)])
    activate = cycle(rate=second * single * ligand,
                     per_cycle=[spend(1, single), spend(1, ligand), form(1, opened)])
    close = cycle(rate=release * opened,
                  per_cycle=[spend(1, opened), form(1, single), form(1, ligand)])
    influx = flow(source=outside, target=inside, rate=passage * opened * outside, publish_total=True)
    efflux = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


subunit, ring, loaded, outbound, golgi, shut, single, opened = (
    cell.stock(cytosol, "gabrr3_" + name, U)
    for name in ("subunit", "ring", "loaded", "outbound", "golgi", "shut", "single", "open")
)
assembly = Homomer(subunit=subunit, ring=ring)
export = coat.Budding(cargo=ring, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("rho3_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=shut).named("rho3_delivery")
gate = RhoGate(shut=shut, single=single, opened=opened, ligand=g.outside,
               inside=g.chloride_in, outside=g.chloride_out)
parts: tuple[Component, ...] = (
    assembly, export, delivery, gate, Access(pool=single).named("rho3_partial_access"),
)
# Supply folded rho3 plus bath GABA. Count five subunits per ring in
# every subsequent stage and single + twice opened in ligand balance.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (subunit, ring, loaded, outbound, golgi, shut, single, opened)
}
