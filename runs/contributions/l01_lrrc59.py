"""PMID 22321063. Follow internalized FGF1 already in cytosol.
At matched generic KPNA1 cargo compare nuclear arrival with and without
LRRC59. Each held FGF1 sequesters one of each importin until Ran release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_kpna1 import alpha, target, nuclear, ran_gtp, complexed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class FgfImport(Component):
    source = (
        "Cellular import dependence on LRRC59, both importins and Ran "
        "from PMID 22321063. Assume rapid ER surface handoff with half "
        "access at 1 U LRRC59. Borrow KPNA1 unit-stock 1 T capture and "
        "release and 2/T carrier sharing. No LRRC59 transfer to nucleus."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(adapter, capacity=limit * adapter, grant=proportional)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=binding * adapter * beta * cargo * receptor / (1 * U + receptor),
                 per_cycle=[move(1, cargo, held), spend(1, adapter), spend(1, beta)])
    enter = cycle(rate=release * held * ran,
                  per_cycle=[move(1, held, delivered), move(1, ran, returning), form(1, inside)],
                  publish_extent=True)


receptor = cell.stock(cytosol, "er_face_lrrc59", U)
cargo = cell.stock(cytosol, "internalized_fgf1", U)
held = cell.stock(cytosol, "kpna1_kpnb1_fgf1", U)
delivered = cell.stock(nucleus, "imported_fgf1", U)
parts: tuple[Component, ...] = (
    FgfImport(receptor=receptor, cargo=cargo, adapter=alpha, beta=target, held=held,
              ran=ran_gtp, delivered=delivered, inside=nuclear, returning=complexed),
    synthesis(receptor, 0 * U / T, source="Optional accessible ER receptor supply."),
    degradation(receptor, 0.05 / T, source="Assume 20 T lifetime without mapping T to hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, cargo, held, delivered)}
