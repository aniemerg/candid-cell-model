"""R-HSA-1564164. Follow soluble N-processed alpha112(V) after BMP1.

P08253 assigns type V cleavage to human MMP2. PMID 8037728 reports
a roughly three-fifths C-terminal product from rabbit MMP9 acting
on bovine soluble V. Transfer only that particular cut to an optional
human MMP9 context, omitting alternative ends. Select material with
remaining processing implicit and no fibril incorporation. Preserve
the BMP1-released N fragments separately from both collagen pieces.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_col5a1 import cut
from runs.contributions.l02_mmp13 import CollagenaseThree
from runs.contributions.l02_mmp15 import active as mmp2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeVGelatinaseChoice(Component):
    source = (
        "Use MMP2 processing as a grouped fragment route with no "
        "assigned cleavage pattern. Give both enzymes equal unit "
        "capture and 5 T processing times as for MMP13 without "
        "assuming experimental rankings. Buffer metals and water."
    )
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    n_side: Stock = reads_amount(U)
    c_side: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(0.2 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    substrate_access = share(substrate, capacity=limit * substrate, grant=proportional)
    enzyme_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    bind = cycle(rate=capture * enzyme * substrate,
                 per_cycle=[move(1, substrate, held), spend(1, enzyme)])
    cut = cycle(rate=cleavage * held,
                per_cycle=[move(1, held, c_side), form(1, n_side), form(1, enzyme)], publish_extent=True)


active = cell.stock(cytosol, "extracellular_active_mmp9", U)
held2, held9, fragments, n_side, c_side = states = tuple(
    cell.stock(cytosol, "matrix_collagen_v_" + label, U)
    for label in ("mmp2", "mmp9", "fragment_set", "n_two_fifths", "c_three_fifths")
)
parts: tuple[Component, ...] = (
    CollagenaseThree(free=mmp2, substrate=cut, held=held2,
                     product=fragments).named("mmp2_type_v"),
    TypeVGelatinaseChoice(substrate=cut, enzyme=active, held=held9, n_side=n_side, c_side=c_side),
    synthesis(active, 0 * U / T, source="Optional processed extracellular MMP9 pulse."),
    degradation(active, 0.05 / T, source="Borrow MMP2 free 20 T lifetime."),
)
# At fixed V supply vary MMP9 and compare MMP2 access to IV.
# Add held2 + held9 + fragments + 0.4 n_side + 0.6 c_side to trimer
# totals. Include each occupied enzyme in its own free-plus-held sum.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, *states)}
