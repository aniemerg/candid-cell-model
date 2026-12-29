"""P47870, human alpha1-beta2-gamma2 structure,
doi:10.1038/s41586-018-0255-3. Use two alpha1, two beta2 and one
gamma2. Borrow pairing and COPII delivery from CPX-2167. Add
a ligand-retaining nonconducting state to the two-site gate.

At fixed beta2 and bath GABA vary recovery. Count two bound GABA
per open or desensitized pentamer and compare TauT substrate and
KCC2 turnover. Count each paired precursor once and all pentamers
twice in alpha1 and beta2 chain balances during this closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import l05_gabaa as g, l11_copii as coat
from runs.contributions.l03_gaba312 import Alpha3Channel
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GabaRecovery(Component):
    source = (
        "Assume desensitization competes equally with ordinary closing "
        "at 1/T. Use a twofold longer refractory residence. Collapse "
        "GABA dissociation and recovery into a single step."
    )
    opened: Stock = reads_amount(U)
    unavailable: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    decay = parameter(1 / T, nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=opened, target=unavailable, rate=decay * opened)
    leave = cycle(rate=reset * unavailable,
                  per_cycle=[move(1, unavailable, closed), form(2, ligand)], publish_extent=True)


beta2 = cell.stock(cytosol, "er_gabrb2", U)
pair = cell.stock(cytosol, "er_gabra1_gabrb2", U)
er, loaded, outbound, golgi, closed, opened, inactive = (
    cell.stock(cytosol, "gaba_122_" + stage, U)
    for stage in ("er", "loaded", "outbound", "golgi", "closed", "open", "desensitized")
)
assembly = g.GabaAssembly(alpha=g.alpha1, beta=beta2, gamma=g.gamma2,
                          pair=pair, assembled=er).named("gabrb2_assembly")
gate = Alpha3Channel(shut=closed, opened=opened, ligand=g.outside,
                     inside=g.chloride_in, outside=g.chloride_out).named("gabrb2_gate")
parts: tuple[Component, ...] = (
    assembly, gate, Access(pool=opened).named("gabrb2_open_access"),
    GabaRecovery(opened=opened, unavailable=inactive, closed=closed, ligand=g.outside),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("gabrb2_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("gabrb2_delivery"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta2, pair, er, loaded, outbound, golgi, closed, opened, inactive)
}
