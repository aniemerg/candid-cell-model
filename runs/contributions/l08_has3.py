"""Human-GEM MAR07568, surface HAS3 with primer available.

Vary UDP-GlcNAc supply at fixed UDP-glucuronate and equal active
HAS1 and HAS3. Compare released HA available for STAB2 and donor
entry into ER via SLC35D1. Each extracellular repeat accounts for
one of each UDP sugar and two released UDP. Buffer the two protons.
Assume the same fraction of accessible repeats for both isoforms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_has1 import donor, uronate, udp, repeats
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceHas3(Component):
    source = (
        "PMID 23303191 human synthases in COS-1 cells, HAS3 retains "
        "more activity than HAS1 under limited UDP-GlcNAc supply. "
        "Assume independent donor midpoints 0.25 and 1 U and 2.5/T "
        "turnover so unit inputs match HAS1 but its low-supply "
        "linear extrapolation underestimates HAS3. No chain length fit."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    turnover = parameter(2.5 / T, nonnegative=True)
    extend = cycle(
        rate=turnover * active * sugar / (half + sugar) * acid / (1 * U + acid),
        per_cycle=[spend(1, sugar), spend(1, acid), form(1, outside), form(2, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_active_has3", U)
parts: tuple[Component, ...] = (
    SurfaceHas3(active=active, sugar=donor, acid=uronate, outside=repeats, released=udp),
    synthesis(active, 0 * U / T, source="Optional HAS3 surface cohort."),
    degradation(active, 0.1 / T, source="Borrow HAS1 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
