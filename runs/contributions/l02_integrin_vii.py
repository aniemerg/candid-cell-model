"""R-HSA-4086216. Alpha2beta1 recognition of collagen VII NC1.

PMID 10366422 identifies divalent-dependent human dermal fibroblast
attachment to NC1. Use mature dimers with two outward NC1 ends.
Allow one receptor and one laminin-332 at separate accessible ends.
This geometry is a comparison assumption, not evidence for ternary
binding. Supply laminin as matrix input in the fibroblast context.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_col7a1 import mature
from runs.contributions.l02_col22a1 import engaged
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l02_laminin332 import secreted, anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeVIIExchange(Component):
    source = (
        "Use independent encounters as in l02_laminin332 (10 T "
        "laminin residence) and l02_integrin_ii (2 T integrin "
        "residence). Allow two unit exchanges per T for each complex."
    )
    state: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(state, capacity=limit * state, grant=proportional)


binary = cell.stock(cytosol, "itga2_itgb1_talin_collagen_vii", U)
ternary = cell.stock(cytosol, "itga2_itgb1_talin_collagen_vii_laminin332", U)
parts: tuple[Component, ...] = (
    TypeVIIExchange(state=anchored).named("laminin_vii_exchange"),
    TypeVIIExchange(state=binary).named("integrin_vii_exchange"),
    TypeVIIExchange(state=ternary).named("dual_vii_exchange"),
    MatrixContact(receptor=engaged, matrix=mature, bound=binary).named("alpha2_vii"),
    MatrixContact(receptor=engaged, matrix=anchored, bound=ternary).named("alpha2_anchored_vii"),
    MatrixContact(receptor=binary, matrix=secreted, bound=ternary,
                  release=0.1 / T).named("laminin_on_alpha2_vii"),
)
# At matched receptor load vary mature VII and compare XXII contact
# and collagenase capture. Both states hold one talin, one receptor
# and six COL7A1 chains. Ternary also holds one laminin trimer.
start: dict[Stock, Quantity] = {binary: 0 * U, ternary: 0 * U}
