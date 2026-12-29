"""G alpha 11 recruits cytosolic RGS3 and can recycle through shared GTP.

Add a GDP-bound G alpha 11 pulse. Compare availability of free active
subunit with or without RGS3, or match the two hydrolysis constants to
isolate sequestration. Include bound complexes in both protein balances.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GAlphaSwitch(Component):
    source = (
        "R03 P49796 rows 288189/288191 and 288210 (IEA). PMC83928 "
        "membrane translocation and active G alpha 11 binding support "
        "recruitment. PMID 16843638 human subunits in yeast suggest "
        "GAP-independent inhibition. Let binding remove free signal and "
        "optionally accelerate hydrolysis on G alpha 11. Assume one-T "
        "bound lifetime vs four T unbound. Borrow l08_bloc3 exchange "
        "scale. Pool activated receptors into one GEF capacity. Ignore "
        "beta-gamma limitation, phosphate and turnover of G alpha 11."
    )
    receptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.25 / T, nonnegative=True)
    accelerated = parameter(1 / T, nonnegative=True)
    # Allow twice the unit-input recruitment demand before rationing.
    ceiling = parameter(2 / T, nonnegative=True)
    signals = share(active, capacity=ceiling * active, grant=proportional)
    regulators = share(free, capacity=ceiling * free, grant=proportional)
    exchange = cycle(
        rate=loading * receptor * donor * resting,
        per_cycle=[move(1, resting, active), move(1, donor, displaced)],
        publish_extent=True,
    )
    reset = flow(source=active, target=resting, rate=basal * active)
    recruit = cycle(
        rate=association * free * active,
        per_cycle=[spend(1, free), spend(1, active), form(1, bound)],
    )
    recycle = cycle(
        rate=accelerated * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, resting)],
        publish_extent=True,
    )


receptor = cell.stock(cytosol, "active_gna11_receptor_capacity", U)
resting = cell.stock(cytosol, "gna11_gdp", U)
active = cell.stock(cytosol, "gna11_gtp", U)
free = cell.stock(cytosol, "available_rgs3", U)
bound = cell.stock(cytosol, "membrane_rgs3_gna11_gtp", U)
signal = GAlphaSwitch(
    receptor=receptor, donor=gtp, displaced=gdp, resting=resting, active=active, free=free, bound=bound,
)
parts: tuple[Component, ...] = (
    signal,
    *(part for protein in (receptor, free) for part in (
        synthesis(protein, 0.1 * U / T, source="Assume supply balancing loss at 1 U free."),
        degradation(protein, 0.1 / T, source="Assume 10 T free lifetime and bound protection."),
    )),
)
start: dict[Stock, Quantity] = {
    receptor: 1 * U, resting: 0 * U, active: 0 * U, free: 1 * U, bound: 0 * U,
}
