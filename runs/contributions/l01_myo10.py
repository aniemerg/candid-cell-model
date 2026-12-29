"""Myosin X delivers DCC to a netrin-exposed filopodial tip.

Q9HD67. PMID 17237772 reports DCC association with myosin X and
localization along filopodia. Model redistribution along preexisting
actin bundles, assuming tip-restricted extracellular netrin access.
Follow only first ligand occupancy without receptor clustering.

At matched NTN1 vary active MYO10 and compare UNC5C displacement
and DSCAM signaling. Count one DCC per receptor state and one
motor per loaded state. One netrin binds each occupied site.
Tracks are catalytic opportunities without additional polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l01_dscam import ligand
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilopodialTransit(Component):
    source = (
        "Assume 1 T delivery at unit ATP and abundant tracks, half "
        "access at 1 U polymer and one representative ATP hydrolysis "
        "per delivery. Buffer water and omit distance dependence."
    )
    loaded: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / (U * T), nonnegative=True)
    arrive = cycle(rate=transit * loaded * atp * lattice / (1 * U + lattice),
                   per_cycle=[move(1, loaded, tip), form(1, motor), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


class DccContact(TransContact):
    source = "Borrow DSCAM unit encounter 1/(U T) and 2 T dwell for loading and ligand capture."


motor, receptor, loaded, tip, bound = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "competent_myo10", "proximal_dcc", "myo10_dcc", "filopodial_dcc", "filopodial_dcc_ntn1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=motor).named("myo10_access"),
    Access(pool=loaded).named("myo10_dcc_access"),
    synthesis(motor, 0 * U / T, source="Optional competent motor supply."),
    degradation(motor, 0.05 / T, source="Assume 20 T free lifetime."),
    DccContact(receptor=receptor, sites=motor, occupied=loaded).named("myo10_load"),
    FilopodialTransit(loaded=loaded, tip=tip, motor=motor, lattice=filament, atp=atp_c, adp=adp_c, pi=phosphate_c),
    DccContact(receptor=tip, sites=ligand, occupied=bound).named("dcc_ntn1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
