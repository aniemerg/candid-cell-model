"""Finite holo-transcobalamin entry in a CD320-positive cell.

Compare Cubam uptake with and without extracellular TCN2-B12. Include
loaded CD320 in the shared pit balance. Each lysosomal B12 records loss
of one receptor and one carrier. Sum with external, docked and loaded
cargo for total B12. No direct supply of processed matrix cofactor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class TranscobalaminEntry(Component):
    source = (
        "R03 P20062 row 197254 EXP. PMID 32898552 human cell lines "
        "show TC-Cbl with CD320 internalized over 30-60 min and suggest "
        "destruction of both proteins without receptor recycling. Select "
        "that limit and lump rapid subsequent proteolysis with entry. "
        "Use one DAB2 pit equivalent as a proxy for shared entry capacity "
        "as in l11_astn1, not evidence of direct adaptor binding. Borrow "
        "l06_cubam synthetic rates, without mapping T to minutes."
    )
    carrier: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    vitamin: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(2 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * carrier * receptor,
                 per_cycle=[spend(1, carrier), move(1, receptor, docked)])
    load = cycle(rate=capture * docked * available,
                 per_cycle=[spend(1, available), move(1, docked, loaded)])
    deliver = cycle(rate=uptake * loaded,
                    per_cycle=[move(1, loaded, vitamin), form(1, available)],
                    publish_extent=True)


carrier = cell.stock(cytosol, "external_tcn2_b12", U)
surface = cell.stock(cytosol, "surface_cd320", U)
docked = cell.stock(cytosol, "cd320_tcn2_b12", U)
loaded = cell.stock(cytosol, "pit_cd320_tcn2_b12", U)
vitamin = cell.stock(cytosol, "lysosomal_free_b12", U)
entry = TranscobalaminEntry(carrier=carrier, receptor=surface, docked=docked,
                            available=pit, loaded=loaded, vitamin=vitamin)
supply = synthesis(surface, 0 * U / T, source="Single cohort pulse. Enable new surface delivery for sustained uptake.")
parts: tuple[Component, ...] = (entry, supply)
# Initial receptor cohort matches Cubam for comparison. No carrier pulse by default.
start: dict[Stock, Quantity] = {
    carrier: 0 * U, surface: 0.25 * U, docked: 0 * U, loaded: 0 * U, vitamin: 0 * U,
}
