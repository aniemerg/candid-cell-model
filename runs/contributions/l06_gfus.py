"""Follow a cytosolic GDP-keto sugar pulse before Golgi transport.

Compare release rates at equal active sites. Follow free GDP-fucose
and the competing TXNRD1 reaction. Sum precursor, bound product and free
donor. Count bound enzyme in the GFUS balance. No glycan incorporation
is inferred from cytosolic donor availability.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FucoseSynthesis(Component):
    source = (
        "Q13630 row 410358 (IEA). Prefer human GFUS NADPH kinetics over "
        "generic GO:0050577 NAD wording. PMC12362431 Fig 5b, measured "
        "GDP-fucose release 0.5 ± 0.1 per second from enzyme-NADPH. "
        "Borrow slow release as a distinct step at illustrative 0.5/T "
        "without calibrating T. Pool epimerizations, reduction and cofactor "
        "exchange. Retain one bound donor per site. Ignore reversible "
        "binding and buffering protons. Only free sites retire."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    chemistry = parameter(2 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    reduce = cycle(
        rate=chemistry * enzyme * precursor * reduced,
        per_cycle=[spend(1, precursor), move(1, enzyme, occupied), move(1, reduced, oxidized)],
        publish_extent=True,
    )
    deliver = cycle(
        rate=release * occupied,
        per_cycle=[move(1, occupied, enzyme), form(1, donor)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_gfus", U)
occupied = cell.stock(cytosol, "gfus_bound_gdp_fucose", U)
precursor = cell.stock(cytosol, "gdp_4_keto_6_deoxymannose", U)
donor = cell.stock(cytosol, "gdp_fucose", U)
reaction = FucoseSynthesis(enzyme=active, occupied=occupied, precursor=precursor, donor=donor,
                           reduced=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.025 * U / T, source="Illustrative supply at starting balance."),
    degradation(active, 0.1 / T, source="Assume slow replacement relative to release."),
)
# Pulse precursor and NADPH explicitly into initially empty product pools.
start: dict[Stock, Quantity] = {active: 0.25 * U, occupied: 0 * U, precursor: 0 * U, donor: 0 * U}
