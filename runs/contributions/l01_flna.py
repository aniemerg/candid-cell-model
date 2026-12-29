"""CPX-122, two FLNA chains. Use one effective attachment set per
dimer in the epithelial l12_tmem67 context. Compare migfilin bridges
and apical positioning as ACTB bundles compete for free dimers.
Count two chains in each shared filamin site and two polymer units
in an isolated crosslink. No geometry or force prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_migfilin import filamin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FilaminCrosslink(Component):
    source = (
        "Assume stable dimers and one ACTB contact per arm on distinct "
        "filaments. Use 1 T unit encounter with 1/2 pair symmetry and "
        "2 T bridge lifetime matching meckelin. Require release before "
        "other partners bind as a spatial exclusion limit."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    capture = parameter(0.5 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=association * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])
    link = cycle(rate=capture * dimer * polymer * polymer,
                 per_cycle=[move(1, dimer, bridge), spend(2, polymer)], publish_extent=True)
    leave = cycle(rate=off * bridge, per_cycle=[move(1, bridge, dimer), form(2, polymer)])


chain = cell.stock(cytosol, "free_flna_chain", U)
bridge = cell.stock(cytosol, "flna_dimer_two_actb", U)
parts: tuple[Component, ...] = (
    FilaminCrosslink(chain=chain, dimer=filamin, polymer=filament, bridge=bridge),
)
start: dict[Stock, Quantity] = {chain: 0 * U, bridge: 0 * U}
