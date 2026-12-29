"""CPX-7724. Endosome-associated MYO6 recruits the LIFT assembly.

PMID 29467281 connects GIPC1, SH3BP4 and LARG with MYO6 and local
Rho-dependent actin assembly. Count one effective set of each per
carrier. Molecular multiplicities are unresolved. Approximate LIFT
recruitment by GIPC1 docking to a MYO6-positive internal vesicle
followed by cooperative capture of SH3BP4 and LARG. Represent Rho
activation through the accessible membrane RhoA pool and DIAPH1.

At matched GIPC1 vary SH3BP4 supply. Compare VEGFR2 transit, TfR pit
occupancy and filament additions. Docked and active each retain one
carrier and adaptor. Active additionally holds LARG and SH3BP4.
Exchange moves free GTP to RhoA, releasing GDP. No motor displacement
or ATP charge assigned to stationary occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import membrane, signal, gtp, gdp
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sh3bp4 import free as sh3bp4
from runs.contributions.l12_gipc1 import free as gipc1, internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdaptorDock(TransContact):
    source = "Borrow GIPC1 unit encounter 1/(U T), assume 2 T residence."


class LiftExchange(Component):
    source = (
        "Assume final assembly at 1/(U² T) and 2 T residence. Only "
        "assembled LARG exchanges nucleotide, turnover 1/T with 1 U "
        "midpoints for each input. Shared RhoSwitch supplies hydrolysis."
    )
    docked: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=bind * docked * adaptor * factor,
                    per_cycle=[move(1, docked, active), spend(1, adaptor), spend(1, factor)])
    release = cycle(rate=off * active,
                    per_cycle=[move(1, active, docked), form(1, adaptor), form(1, factor)])
    exchange = cycle(rate=turnover * active * rho / (1 * U + rho) * gtp / (1 * U + gtp),
                     per_cycle=[move(1, rho, loaded), move(1, gtp, gdp)], publish_extent=True)


larg, docked, active = states = tuple(cell.stock(cytosol, label, U) for label in (
    "lift_available_arhgef12", "lift_myo6_gipc1", "lift_myo6_gipc1_sh3bp4_arhgef12",
))
parts: tuple[Component, ...] = (
    AdaptorDock(receptor=gipc1, sites=internal, occupied=docked),
    LiftExchange(docked=docked, adaptor=sh3bp4, factor=larg, active=active,
                 rho=membrane, loaded=signal, gtp=gtp, gdp=gdp),
    Access(pool=gipc1).named("lift_gipc1_access"),
    Access(pool=docked).named("lift_docked_access"),
    Access(pool=larg).named("lift_larg_access"),
    synthesis(larg, 0 * U / T, source="Optional competent LARG input."),
    degradation(larg, 0.1 / T, source="Assume 10 T unbound lifetime like ARHGAP18."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
