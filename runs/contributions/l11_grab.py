"""Compare PKD2 delivery with and without GRAB at fixed Rabin8.
Include the empty complex in both protein totals. Each productive
exchange releases GDP and binds GTP. GDP rebinding cancels release.
When GTP is scarce, the intermediate can reduce Rabin8 substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_rabin8 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GrabExchange(Component):
    source = (
        "R-HSA-8876190 Q8TBN0. PMC3820881 purified GRAB/Rab8 "
        "exchange efficiency 2.6e4 M^-1 s^-1 motivates a bimolecular "
        "low substrate approximation. Collapse short ternary states. "
        "PMID 24140058 Rab11-linked membrane recruitment. Assume "
        "overlap with accessible Rabin8 substrate after GDI release, "
        "protected bound GEF, equal nucleotide encounter rates and "
        "DENND5A unit encounters with 2/T free access. No molarity "
        "or seconds conversion to U and T."
    )
    gef: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(gef, capacity=limit * gef, grant=proportional)
    choice = share(empty, capacity=limit * empty, grant=proportional)
    strip = cycle(rate=encounter * gef * off,
                  per_cycle=[move(1, off, empty), spend(1, gef), form(1, displaced)])
    abort = cycle(rate=loading * empty * displaced,
                  per_cycle=[move(1, empty, off), form(1, gef), spend(1, displaced)])
    activate = cycle(rate=loading * empty * donor,
                     per_cycle=[move(1, empty, on), form(1, gef), spend(1, donor)], publish_extent=True)


gef = cell.stock(cytosol, "membrane_accessible_rab3il1", U)
empty = cell.stock(cytosol, "nucleotide_free_rab8a_grab", U)
parts: tuple[Component, ...] = (
    GrabExchange(gef=gef, off=resting, empty=empty, on=active, displaced=gdp, donor=gtp),
    synthesis(gef, 0 * U / T, source="Optional localized GRAB pulse."),
    degradation(gef, 0.1 / T, source="Borrow Rabin8 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {gef: 0 * U, empty: 0 * U}
