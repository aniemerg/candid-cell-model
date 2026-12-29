"""Conditional CMA capture removes GAPDH equivalents from triose oxidation.

R-HSA-9626276 and PMID 18644871 (isolated rat lysosomes, GAPDH uptake
and receptor assembly). Use lumenal HSP90 only, distinct from cytosolic
R2TP. Count one docking monomer per functional receptor set, absorbing
other multimer subunits and Hsc70 into capture and translocation rates.
No molecular copy number inferred for the translocon. Only a small
assumed accessible fraction of GAPDH is presented during induced CMA.
Basal GAPDH loss remains with l10_gapdh. Stop at lumenal delivery.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_gapdh import gapdh
from runs.nuclear_inventory import cell


class LampTransition(Component):
    source = (
        "Assume binding at 0.05/(U T) to match basal loss at 1 U docking "
        "sites. Allow one transition per T at 1 U lumenal chaperone. "
        "Premature HSP90 dissociation permits retry before uptake."
    )
    donor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(0.05 / (U * T), nonnegative=True)
    stabilize = parameter(1 / (U * T), nonnegative=True)
    dissociate = parameter(0.5 / T, nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(donor, capacity=limit * donor, grant=proportional)
    dock = cycle(
        rate=capture * donor * receptor,
        per_cycle=[move(1, receptor, docked), spend(1, donor)],
        publish_extent=True,
    )
    assemble = cycle(
        rate=stabilize * chaperone * docked,
        per_cycle=[move(1, docked, stable), spend(1, chaperone)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociate * stable,
        per_cycle=[move(1, stable, docked), form(1, chaperone)],
        publish_extent=True,
    )
    uptake = cycle(
        rate=transport * stable,
        per_cycle=[move(1, stable, receptor), form(1, chaperone), form(1, delivered)],
        publish_extent=True,
    )


receptor = cell.stock(lysosome, "lamp2a_docking_sets", U)
docked = cell.stock(lysosome, "lamp2a_gapdh", U)
hsp90 = cell.stock(lysosome, "lumenal_hsp90_sets", U)
stable = cell.stock(lysosome, "lamp2a_gapdh_hsp90", U)
cargo = cell.stock(lysosome, "lumenal_gapdh", U)
parts: tuple[Component, ...] = (
    LampTransition(donor=gapdh, receptor=receptor, docked=docked, chaperone=hsp90,
                   stable=stable, delivered=cargo),
)
# Supply available docking sets for induced CMA. Finite chaperone cohort.
start: dict[Stock, Quantity] = {
    receptor: 0 * U, docked: 0 * U, hsp90: 0.25 * U, stable: 0 * U, cargo: 0 * U,
}
