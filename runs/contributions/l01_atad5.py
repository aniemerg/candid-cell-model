"""An S-phase pulse of nuclear PCNA rings after local replication.

Loaded + occupied + free counts residual CPX-538 rings. Occupied also
holds one complete ATAD5-RFC each. Only unoccupied enzyme turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ClampReturn(Component):
    source = (
        "CPX-26030, inferred 1:1:1:1:1 roster. DOI 10.1038/s41594-024-01332-4 "
        "human ATAD5-RFC structural and unloading assays motivate a bound "
        "intermediate without reverse loading. Lump opening, dissociation "
        "and recycling into ATP-dependent completion. Charge one effective "
        "ATP per turnover without inferring hydrolysis at all four sites. "
        "Assume rapid nuclear exchange with cytosol as in l04_cdk2."
    )
    active: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Comparable 1 T encounter and completion delays at unit inputs.
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    engage = cycle(
        rate=capture * active * loaded,
        per_cycle=[spend(1, active), spend(1, loaded), form(1, occupied)],
    )
    unload = cycle(
        rate=turnover * occupied * atp,
        per_cycle=[spend(1, occupied), form(1, active), form(1, free), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_atad5_rfc", U)
loaded = cell.stock(nucleus, "postreplicative_pcna", U)
occupied = cell.stock(nucleus, "atad5_rfc_pcna", U)
free = cell.stock(nucleus, "free_pcna_rings", U)
recycling = ClampReturn(
    active=active, loaded=loaded, occupied=occupied, free=free, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
supply = synthesis(active, 0.01 * U / T, source="Maintain one unloader per five pulse rings.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime outside turnover complexes.")
parts: tuple[Component, ...] = (recycling, supply, loss)
# Optional 1 U loaded pulse. No pre-existing free tracer.
start: dict[Stock, Quantity] = {active: 0.2 * U, loaded: 0 * U, occupied: 0 * U, free: 0 * U}
