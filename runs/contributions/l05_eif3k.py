"""Assemble the d/k/l sets used by the shared eIF3c route.

Q9UBQ5 PMID 17581632 and 25849773. doi:10.15252/embj.2022112362
supports a separable k/l pair. Only model completion of the full
particle, without claiming absolute dependence of initiation on k.
The existing scaffold includes all three. Compare equivalent pulses
redistributed from this scaffold to individual modules at equal d, l,
c, remainder and i input. Count one k through d/k/l, c recruitment,
assembled eIF3 and scanning. Follow CDC25C starts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount, spend
from runs import expression_sources
from runs.contributions import l06_eif3c as core
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Eif3Pair(Component):
    source = (
        "PMC4135593. Treat d/k/l as a matched set before c binding, "
        "without requiring a direct d contact. Assume k/l exchange "
        "with 2/(U T) association and 0.5/T release as for eIF3c."
    )
    k: Stock = reads_amount(U)
    l: Stock = reads_amount(U)
    d: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    bind = cycle(rate=core.parts[0].binding * k * l, per_cycle=[move(1, k, pair), spend(1, l)])
    split = cycle(rate=core.parts[0].off * pair, per_cycle=[move(1, pair, k), form(1, l)])
    match = cycle(rate=core.parts[0].binding * pair * d,
                  per_cycle=[move(1, pair, complete), spend(1, d)], publish_extent=True)


k, l, d, pair = (cell.stock(cytosol, name, U) for name in (
    "free_eif3k", "free_eif3l", "free_eif3d", "eif3_kl_pair",
))
parts: tuple[Component, ...] = (
    Eif3Pair(k=k, l=l, d=d, pair=pair, complete=core.partners),
    *(rule for stock, label in ((k, "k"), (l, "l"), (d, "d")) for rule in (
        SubunitAccess(free=stock).named("eif3" + label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional subunit arrival."),
        degradation(stock, 0.05 / T, source="Borrow eEF2 free lifetime of 20 T."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (k, l, d, pair)}


# EIF3K (UniProt Q9UBQ5, GO:0003743) supplies the cytosol pool read by Eif3Pair.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "EIF3K", k, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
