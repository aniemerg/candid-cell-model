"""R-HSA-8940309. PMC3757184 reports PGC-1alpha and ERRalpha
occupancy at Perm1 ERRE2 in C2C12 and gene-specific Pdk4 repression.
Use this response only with muscle-like promoter input. Retain the
single PDK4 synthesis flow and its separate hepatic PPARalpha control.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share,
)
from runs.contributions import translation as tr
from runs.contributions.l03_esrra import ErrInduction, receptor
from runs.contributions.l03_pdk4 import perm1
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MuscleInduction(ErrInduction):
    source = (
        "Borrow ESRRA recruitment because reporter occupancy was "
        "comparable. Assume one T to reach the effective nuclear pool. "
        "Ignore PERM1 outside this regulatory fraction."
    )


locus = cell.stock(nucleus, "perm1_promoter", U)
bound = cell.stock(nucleus, "perm1_erralpha_pgc1a", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "perm1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    MuscleInduction(factor=receptor, coactivator=product, locus=locus, bound=bound,
                    message=message, precursor=precursor, imported=perm1),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_perm1"),
    tr.MessageDecay(message=message, inactive=inactive).named("perm1_decay"),
    degradation(perm1, 0.05 / T, source="Borrow ESRRA free lifetime of 20 T."),
    SharedDraw(pool=bound).named("nucleus_perm1_erralpha_pgc1a_shared_draw"),
)
# At matched PGC-1alpha vary available loci. Compare PDK4 input
# and PDC phosphorylation at fixed active plus inhibited E1.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor)
}
