"""Illustrative matrix ALDH2 turnover. Count complexes separately from subunits."""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.destinations import subunit, tetramer
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TetramerAccess(Component):
    source = "Share a fixed synthetic processing capacity. Only requests scale with stock."
    assembled: Stock = reads_amount(U)
    ceiling = parameter(1 * U / T, nonnegative=True)
    sharing = share(assembled, capacity=ceiling, grant=proportional)


class Dissociation(Component):
    source = (
        "R03 P05091 row 125350 (matrix, TAS) and RCSB 8SHS biological assembly "
        "as cited in destinations.Tetramerization (four identical chains). "
        "Hypothesize direct return of all four chains to the existing assembly "
        "pool, with no intermediate or refolding delay. Synthetic rate."
    )
    assembled: Stock = reads_amount(U)
    reusable: Stock = reads_amount(U)
    release = parameter(0.15 / T, nonnegative=True)
    separate = cycle(
        rate=release * assembled,
        per_cycle=[spend(1, assembled), form(4, reusable)],
        publish_extent=True,
    )


class TetramerClearance(Component):
    source = (
        "RCSB 8SHS four-chain account only. Hypothetical irreversible loss "
        "of the entire complex. Record retired subunit equivalents, without "
        "specifying products or mechanism. Default closed cohort excludes "
        "this loss by design. Its biological rate is unknown."
    )
    assembled: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    loss = parameter(0 / T, nonnegative=True)
    remove = cycle(
        rate=loss * assembled,
        per_cycle=[spend(1, assembled), form(4, retired)],
        publish_extent=True,
    )


cleared = cell.stock(matrix, "aldh2_cleared_tetramer_subunits", U)
dissociation = Dissociation(assembled=tetramer, reusable=subunit)
clearance = TetramerClearance(assembled=tetramer, retired=cleared)
parts: tuple[Component, ...] = (TetramerAccess(assembled=tetramer), dissociation, clearance)
# Cumulative retirements since the start of this illustrative cohort.
start: dict[Stock, Quantity] = {cleared: 0 * U}
