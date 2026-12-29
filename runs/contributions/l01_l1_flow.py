"""R-HSA-443779, PMID 18478542 and PMC2890194. Growth cone pulse
with permissive homophilic contacts and ongoing retrograde actin flow.
Compare endocytosis at matched AP2 and varying radixin alongside
ezrin. Add central and radixin-bound to L1CAM totals. The latter
retains phospho-RDX, PIP2 and one filament subunit until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_l1cam import L1Anchor, surface, anchored, tether, neck, captured
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_radixin import tether as radixin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class L1Radixin(L1Anchor):
    source = "Treat RDX as an alternative ERM partner with ezrin capture and release rates."


class RetrogradeL1(Component):
    source = (
        "Assume 2 T transit matching ERM residence. Release intact "
        "tether at central arrival and expose AP2 motif there. Borrow "
        "L1Entry capture scale with escape back to mixed surface."
    )
    ezr: Stock = reads_amount(U)
    rdx: Stock = reads_amount(U)
    free_ezr: Stock = reads_amount(U)
    free_rdx: Stock = reads_amount(U)
    central: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    travel = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=travel * ezr, per_cycle=[move(1, ezr, central), form(1, free_ezr)])
    second = cycle(rate=travel * rdx, per_cycle=[move(1, rdx, central), form(1, free_rdx)])
    capture = cycle(rate=binding * central * pit,
                    per_cycle=[move(1, central, loaded), spend(1, pit)], publish_extent=True)


bound = cell.stock(cytosol, "neuronal_l1cam_rdx_actb", U)
central = cell.stock(cytosol, "central_surface_l1cam", U)
parts: tuple[Component, ...] = (
    L1Radixin(first=surface, second=radixin, pair=bound),
    Access(pool=anchored).named("l1_ezrin_access"),
    Access(pool=bound).named("l1_radixin_access"),
    RetrogradeL1(ezr=anchored, rdx=bound, free_ezr=tether, free_rdx=radixin,
                 central=central, pit=neck, loaded=captured),
)
start: dict[Stock, Quantity] = {bound: 0 * U, central: 0 * U}
