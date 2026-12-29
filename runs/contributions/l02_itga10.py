"""R-HSA-216043. Type II contact before or after talin attachment.

PMID 9685391 identifies a type II binding beta1 integrin on bovine
chondrocytes. PMID 15713743 supports cartilage context in mice.
Select preassembled human alpha10beta1. Permit initial contact without
talin as well as attachment before ligand binding. Count one exposed
prealignment collagen trimer per receptor contact. Divalent ions
buffered. No specific mechanical or developmental response inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l12_krit1 import TalinAttachment, filament, talin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeTwoRecognition(Component):
    source = (
        "Borrow alpha11beta1 unit binding scale. Assume 2 T contact "
        "and talin residence in the ternary complex, 1 T in both "
        "binary complexes. Same twofold stabilization in either "
        "binding order. Permit three unit demands per receptor state."
    )
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    matrix: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    free_access = share(free, capacity=limit * free, grant=proportional)
    bound_access = share(bound, capacity=limit * bound, grant=proportional)
    bind = cycle(rate=capture * free * matrix,
                 per_cycle=[move(1, free, bound), spend(1, matrix)], publish_extent=True)
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, free), form(1, matrix)])


receptor, contact, engaged, adhesion = states = tuple(
    cell.stock(cytosol, "itga10_itgb1_" + label, U)
    for label in ("surface", "collagen_ii", "talin", "talin_collagen_ii")
)
parts: tuple[Component, ...] = (
    TypeTwoRecognition(free=receptor, bound=contact, matrix=fibril).named("alpha10_contact"),
    TypeTwoRecognition(free=engaged, bound=adhesion, matrix=fibril,
                       release=0.5 / T).named("alpha10_adhesion"),
    TalinAttachment(tracks=filament, tail=receptor, talin=talin, attached=engaged,
                    release=1 / T).named("alpha10_talin_first"),
    TalinAttachment(tracks=filament, tail=contact, talin=talin,
                    attached=adhesion).named("alpha10_talin_second"),
)
# At fixed alpha10beta1 vary actin-associated talin supply. Compare
# type II/XI pairing and MMP13 capture. Count both collagen states
# as three COL2A1 chains each. Only engaged and adhesion hold talin.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
