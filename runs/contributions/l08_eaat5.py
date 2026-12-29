"""O00341 RHEA:70699, PMID 9108121 and PMC3117175. Human
EAAT5 expression studies support low transport capacity and slow
anion gating. Model retinal surface protomers in two coarse states:
uptake-competent or conducting. Assume substrate sensing without
appreciable depletion by transient sites. Only completed uptake
uses glutamate, 3 Na, 1 H and returns 1 K.

Compare glutamate available for GluA1 and Na/K pump use with and
without the anion state. Count external and internal Cl separately
from coupled uptake. No fixed chloride count per transport cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_eaat2 as pools
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_eaat3 import uptake_type
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SlowUptake(uptake_type(1 * U, 0.16 / T)):
    source = (
        "Assume one tenth EAAT2 turnover and matched apparent substrate "
        "midpoints. Hold inward drive and neglect reverse transport."
    )


class AnionState(Component):
    source = (
        "Use a single lag with assumed 1 T minimum activation time "
        "and 2 T residence. Require external sodium and glutamate. "
        "Assume weak Cl passage, 0.05/T at unit open sites under "
        "zero voltage and equal volumes. No transfer of SCN currents."
    )
    free: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    sodium: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    activation = parameter(1 / T, nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    _drive = signal / (1 * U + signal) * sodium / (3 * U + sodium)
    gate = flow(source=free, target=opened, rate=activation * free * _drive)
    close = flow(source=opened, target=free, rate=reset * opened)
    entry = flow(source=co, target=ci, rate=permeability * opened * co, publish_total=True)
    exit_cl = flow(source=ci, target=co, rate=permeability * opened * ci, publish_total=True)


carrier = cell.stock(cytosol, "available_eaat5", U)
opened = cell.stock(cytosol, "anion_conducting_eaat5", U)
route = SlowUptake(carrier=carrier, bath=pools.outside, inside=pools.glutamate,
                   no=pools.sodium_out, ni=pools.sodium_in, ko=pools.potassium_out,
                   ki=pools.potassium_in, ho=pools.h_out, hi=pools.h_in)
parts: tuple[Component, ...] = (
    route, Access(pool=carrier).named("eaat5_access"),
    AnionState(free=carrier, opened=opened, signal=pools.outside, sodium=pools.sodium_out,
               ci=chloride_in, co=chloride_out),
    synthesis(carrier, 0 * U / T, source="Optional retinal cohort."),
    degradation(carrier, 0.1 / T, source="Borrow EAAT2 lifetime for available sites."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, opened: 0 * U}
