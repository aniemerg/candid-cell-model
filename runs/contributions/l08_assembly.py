"""Illustrative reversible assembly of nuclear export carriers.

R03 CPX-2433, ComplexTab line 2219, lists Q9H1B4(2) and Q9UKK6(2).
Complex properties describes two NXF5-NXT1 heterodimers. The evidence
(ECO:0005546) is inferred from paralogy. Neither assembly order nor rates
are established here. Assume that only free nuclear carriers dissociate,
competing with cargo for access, and that returning carriers stay intact.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, priority, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l08_export as export
from runs.nuclear_inventory import cell, nucleus


class CarrierAssembly(Component):
    source = "CPX-2433 stoichiometry and Complex assembly. Synthetic two-step kinetics."
    nxf5: Stock = reads_amount(U)
    nxt1: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)

    pairing = parameter(1 / (U * T), nonnegative=True)
    unpairing = parameter(0.25 / T, nonnegative=True)
    association = parameter(0.5 / (U * T), nonnegative=True)
    dissociation = parameter(0.1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(dimer, capacity=ceiling * dimer, grant=proportional)

    pair = cycle(
        rate=pairing * nxf5 * nxt1,
        per_cycle=[spend(1, nxf5), spend(1, nxt1), form(1, dimer)],
        publish_extent=True,
    )
    split = cycle(
        rate=unpairing * dimer,
        per_cycle=[spend(1, dimer), form(1, nxf5), form(1, nxt1)],
        publish_extent=True,
    )
    assemble = cycle(
        rate=association * dimer * dimer,
        per_cycle=[spend(2, dimer), form(1, carrier)],
        publish_extent=True,
    )
    # Give export first call on the same ceiling used to meter mature RNA.
    # Release is the sole remaining claimant and can use only the spare rate.
    carrier_access = share(
        carrier, capacity=export.carriers.ceiling * carrier, grant=priority(export.carriers.depart),
    )
    release = cycle(
        rate=dissociation * carrier,
        per_cycle=[spend(1, carrier), form(2, dimer)],
        publish_extent=True,
    )


nxf5 = cell.stock(nucleus, "free_nxf5", U)
nxt1 = cell.stock(nucleus, "free_nxt1", U)
dimer = cell.stock(nucleus, "nxf5_nxt1_dimer", U)
assembly = CarrierAssembly(nxf5=nxf5, nxt1=nxt1, dimer=dimer, carrier=export.free)
parts: tuple[Component, ...] = (assembly,)
# Synthetic starting cohort has all tracked subunits in the existing carrier pool.
start: dict[Stock, Quantity] = {nxf5: 0 * U, nxt1: 0 * U, dimer: 0 * U}

parts = (*parts, *shared_draws(nxf5))
