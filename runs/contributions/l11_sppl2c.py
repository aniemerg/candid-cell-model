"""With equal free STX5 and matched early and Golgi partners vary
ER SPPL2C. Compare SEC24D loading and YKT6 assembly. Count intact
STX5 and each domain separately, one remnant per released domain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l11_gosr2 import syntaxin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SyntaxinCleavage(Component):
    source = (
        "Q8IUH8 PMID 30733281 Fig 4B STX5 processing in human cell "
        "expression system. Limit to an optional germ-cell context. "
        "Endogenous extent unknown. Exclude STX6 and assume only free "
        "STX5 accesses ER protease. One intramembrane cut releases "
        "an N-terminal fragment unable to support anchored fusion. "
        "Buffer water. Borrow unit assembly hazard at 1 U protease "
        "from GOSR2, absorbing ER residence in the effective rate."
    )
    protease: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=cleavage * protease * intact,
                per_cycle=[move(1, intact, tail), form(1, stub)], publish_extent=True)


active, released, stub = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_active_sppl2c", "released_stx5_n_terminal", "stx5_er_stub",
))
parts: tuple[Component, ...] = (
    SyntaxinCleavage(protease=active, intact=syntaxin, tail=released, stub=stub),
    synthesis(active, 0 * U / T, source="Optional ER protease pulse."),
    degradation(active, 0.05 / T, source="Borrow GOSR2 20 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
