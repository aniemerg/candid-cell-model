"""R-HSA-9840408, PMIDs 32132706, 32132707 and 37550454.
Restrict to an OMA1-dependent stress response and a finite cohort
already presenting its cleavage site in the IMS. Pool cutting with
cytosolic release. No claim of universal OMA1 dependence. Use two
tetramers per cytosolic octamer from the structural study, with
pairwise assembly as illustrative intermediates only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_oma1 import active, OpaCleavage
from runs.contributions.l03_dele1_hri import fragment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PairEnds(Component):
    source = (
        "Assume rapid stable association on the pulse timescale. "
        "Choose one pairing per T at 1 U of each successive size "
        "to compare with the effective unit HRI encounter slope."
    )
    unit: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * unit * unit,
                 per_cycle=[spend(2, unit), form(1, pair)], publish_extent=True)


long, stub, tail, dimer, tetramer = (
    cell.stock(cytosol, "dele1_" + label, U)
    for label in ("ims_exposed", "retained_n_end", "released_c_end", "dimer", "tetramer")
)
# Reuse the active zinc enzyme and assume the same effective cleavage
# slope as OPA1. Its lifetime limits exposure of both substrate sets.
parts: tuple[Component, ...] = (
    OpaCleavage(enzyme=active, long=long, short=tail, remnant=stub).named("oma1_dele1"),
    PairEnds(unit=tail, pair=dimer).named("dele1_dimer"),
    PairEnds(unit=dimer, pair=tetramer).named("dele1_tetramer"),
    PairEnds(unit=tetramer, pair=fragment).named("dele1_octamer"),
)
# Supply 8 U exposed substrate and compare HRI occupancy at fixed heme
# with and without an OMA1 pulse. Stubs count released C termini across
# 1, 2, 4 and 8 chain states, including HRI-bound octamers.
start: dict[Stock, Quantity] = {s: 0 * U for s in (long, stub, tail, dimer, tetramer)}
