"""Q9Y448, PMID 21402792 and Kern et al., J Cell Biol 213:315
(2016). Human mitotic SKAP supports Astrin plus-end tracking.
Resolve the astral cohort separately from kinetochore recruitment
without requiring a visit to the tip before NDC80 capture.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mapre1 import eb1, polymer
from runs.contributions.l12_spag5 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AstralTracking(Component):
    source = (
        "Assume short KNSTRN in the preassembled mitotic complex. "
        "One complex per available EB1 dimer, borrowing KIF18B "
        "association 1/(U T), 1 T residence and 1 U polymer proxy "
        "for end availability. Count no lattice consumption."
    )
    complex_pool: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    track_end = cycle(rate=capture * complex_pool * end * track / (1 * U + track),
                      per_cycle=[move(1, complex_pool, occupied), spend(1, end)], publish_extent=True)
    leave = cycle(rate=off * occupied,
                  per_cycle=[move(1, occupied, complex_pool), form(1, end)])


tip = cell.stock(cytosol, "astral_eb1_astrin_knstrn", U)
parts: tuple[Component, ...] = (
    AstralTracking(complex_pool=free, end=eb1, track=polymer, occupied=tip),
    Access(pool=free).named("mitotic_astrin_access"),
)
# Compare KIF18B recruitment and Astrin-bound PP1 across EB1 inputs.
# Count tip toward both EB1 dimers and mitotic Astrin-SKAP complexes.
start: dict[Stock, Quantity] = {tip: 0 * U}
