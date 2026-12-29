"""Capture shed type XIII collagen on available nidogen-2.

Q5TAT6, PMID 11956183 reports nanomolar-range ectodomain binding
to immobilized nidogen-2 by surface plasmon resonance. Distinct
recognition regions for fibronectin and nidogen-2 permit a model
of separate matrix patches without assuming overlapping epitopes.
Select initially accessible, unoccupied NID2. Require local release
before redistribution to fibronectin or a type IV network node.

Vary available NID2 at matched type XIII shedding. Compare alpha1beta1
engagement on fibronectin and NID2–collagen IV assembly. The contact
retains one NID2 and a single shed trimer, three ectodomain chains.
Membrane remnants remain in the existing cleavage balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_nid2 import free
from runs.contributions.l02_col13a1 import released
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NidogenRetention(MatrixContact):
    source = (
        "Borrow type XIII fibronectin capture 1/(U T) and 10 T residence "
        "to isolate site supply. No conversion from nanomolar to U."
    )


held = cell.stock(cytosol, "matrix_nid2_col13a1_ectodomain", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("matrix_nid2_access"),
    Access(pool=released).named("col13a1_ectodomain_access"),
    NidogenRetention(receptor=released, matrix=free, bound=held, release=0.1 / T),
)
start: dict[Stock, Quantity] = {held: 0 * U}
