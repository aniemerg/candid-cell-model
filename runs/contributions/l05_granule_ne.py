"""Human-GEM MAR06741. Keep DBH turnover and ascorbate use in
the chromaffin granule of l07_dbh. PMC2973888 supports calcium-
triggered catecholamine discharge in mouse chromaffin cells. Treat
one granule-equivalent of product as a standard load. Match it to
one Rab3-docked membrane capacity before priming, without moving
noradrenaline through cytosol. Keep VMAT1 and copper charges upstream.

At matched VMAT1 input vary granule ascorbate and follow NET uptake
or extracellular alpha1A engagement under conditional coexpression.
Count one noradrenaline in loaded, primed and opened granules before
extracellular delivery. Count those three membrane states in the
dense-core balance. Only primed holds CAPS. NSF resets cis SNAREs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l11_cadps2 as dc
from runs.contributions.l07_dbh import product
from runs.contributions.l08_net import external
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_npy import NpyDischarge
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleCommitment(Component):
    source = "Assume cargo and docking capacity coincide within 1 T at unit supply."
    cargo: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    match = cycle(rate=rate * cargo * docked,
                  per_cycle=[move(1, docked, loaded), spend(1, cargo)], publish_extent=True)


class NoradrenalineDischarge(NpyDischarge):
    source = "Borrow NPY 0.5 T discharge after pore opening, assuming equal effective volumes."


loaded, primed, opened = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "docked_noradrenaline_granules", "primed_noradrenaline_granules", "open_noradrenaline_granules",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=dc.docked).named("dense_core_docked_access"),
    Access(pool=primed).named("primed_noradrenaline_access"),
    GranuleCommitment(cargo=product, docked=dc.docked, loaded=loaded),
    dc.DenseCoreRelease(docked=loaded, caps=dc.caps, occupied=primed, fused=opened, signal=dc.calcium,
                        ready=dc.ready, cis=dc.cis).named("noradrenaline_priming"),
    NoradrenalineDischarge(opened=opened, fused=dc.fused, peptide=external),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
