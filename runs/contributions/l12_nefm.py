"""UniProt P07197, PMIDs 12432080 and 36980250. Select the
NEFL:NEFM heterodimer and lump subsequent oligomerization into
incorporated tetramer equivalents. Assume a shared soluble pool
before regional sorting. Do not require NEFM in every dendritic
contact given limited spine colocalization.

Compare sacsin occupancy and GluN1 anchor supply at fixed soluble
NEFL with varying NEFM. Count one of each chain per dimer, two
each per packed unit. No physical filament length inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_sacs import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l04_hub_lc1 import nefm as medium


class NeurofilamentPacking(Component):
    source = (
        "Borrow intermediate filament packing scale from K1/K10, "
        "1 T fractional depletion at unit dimer input. Assume "
        "stable incorporation over a short neuronal pulse."
    )
    pair: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    rate = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=rate * pair * pair,
                     per_cycle=[spend(2, pair), form(1, packed)], publish_extent=True)


pair, packed = states = tuple(cell.stock(cytosol, name, U) for name in ("nefl_nefm_dimer", "nefl_nefm_packed_tetramers"))
parts: tuple[Component, ...] = (
    SkaPairing(first=soluble, second=medium, pair=pair, off=0.25 / T).named("nefl_nefm_pairing"),
    Access(pool=pair).named("nefl_nefm_dimer_access"),
    NeurofilamentPacking(pair=pair, packed=packed),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
