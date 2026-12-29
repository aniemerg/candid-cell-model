"""Type X collagen can leave pericellular mats for existing fibrils.

R-HSA-2213208 Q03692 and P02458. PMIDs 2307289 and 2236017 in
embryonic chick cartilage support secondary association with type II
containing fibrils. Restrict attention to a subset of these surfaces
identified by an existing II/XI link. Each link marks one accessible
patch, without requiring a chemical interaction with the link or
claiming all fibrils need type XI for binding. IX is background.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_cartilage_lox import linked
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXAssociation(Component):
    source = (
        "Supply folded COL10A1 homotrimer units through shared COPII "
        "and assume unit recovery in pericellular mats. Borrow type I "
        "2 T secretion. Assume equal 2 T mat release and return, 1 T "
        "patch capture at unit input, slower 4 T release. One trimer "
        "per effective patch. Allow both mobile demands at unit input."
    )
    golgi: Stock = reads_amount(U)
    mat: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    disperse = parameter(0.5 / T, nonnegative=True)
    recover = parameter(0.5 / T, nonnegative=True)
    attach = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    secrete = flow(source=golgi, target=mat, rate=delivery * golgi)
    spread = flow(source=mat, target=mobile, rate=disperse * mat)
    rejoin = flow(source=mobile, target=mat, rate=recover * mobile, publish_total=True)
    bind = cycle(rate=attach * patch * mobile,
                 per_cycle=[move(1, patch, associated), spend(1, mobile)], publish_extent=True)
    unbind = cycle(rate=release * associated,
                   per_cycle=[move(1, associated, patch), form(1, mobile)])


folded, loaded, outbound, golgi, mat, mobile, associated = stages = tuple(
    cell.stock(cytosol, "collagen_x_" + label, U)
    for label in ("er_trimer", "loaded", "outbound", "golgi", "matrix_mat",
                  "matrix_mobile", "on_ii_xi_fibril")
)
transport = Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                    arrived=golgi).named("type_x_export")
route = TypeXAssociation(golgi=golgi, mat=mat, mobile=mobile, patch=linked, associated=associated)
parts: tuple[Component, ...] = (transport, route)
# At fixed II/XI site input vary trimer supply and compare other COPII
# delivery and return to mats. Include associated in both linked and
# type X totals. Three times sum(stages) counts COL10A1 chains.
start: dict[Stock, Quantity] = {s: 0 * U for s in stages}
