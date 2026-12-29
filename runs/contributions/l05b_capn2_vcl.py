"""R-HSA-9861485. Calpain-2 cuts vinculin, and the vinculin it cuts is
the pool five other components are waiting for.

The protease is already here: l09_calpain holds resting and
calcium-activated m-calpain, cleaves talin into head and rod, and
l01_capn2_pxn adds paxillin as a second substrate with the same
per-enzyme rate; l01_cast_capn2 holds it back with calpastatin. The
substrate is here too: l01_vcl holds binding-competent vinculin and
spends it to protect force-opened alpha-catenin at E-cadherin, while
l01_pxn_vcl, l01_tln1, l01_synm, l06_jup_vcl and the integrin complexes
all draw on the same pool. Vinculin cleavage, which the event names, was
missing, so nothing removed vinculin from that pool.

How this changes the substrate reaching the next stage. It removes it.
Every cut takes one competent vinculin out of the pool that those
contacts share and leaves two fragments that none of them can use: the
head keeps the talin and alpha-catenin binding surface but has lost the
tail that binds actin, and the tail has lost the head, so neither
substitutes for the intact protein in any contact modeled here. The
fragments are therefore counted and given no contact of their own, which
is the conservative reading; nothing here claims a signaling role for
either piece. Because the pool was already shared by several components
and now has a consumer that destroys rather than returns its material,
it needed one allocation policy, which is added with its declaration in
l01_vcl.

Conditional on the same cell state as the other cuts. The enzyme read
here is the calcium-activated form of l09_calpain, so with no calcium
pulse there is no cleavage, and calpastatin in l01_cast_capn2 withdraws
the same active pool, so inhibitor level sets how much vinculin
survives. Talin, paxillin and vinculin cleavage all read that one pool
without occupying it, so they add rather than divide one protease; that
approximation is inherited from l01_capn2_pxn and matters only if the
protease becomes scarce.

Measured values recorded, not applied. CAPN2 is 1.1e5 copies per cell
and the CAPNS1 half-lives are 122.0 and 112.6 h in non-dividing primary
hepatocytes (PMID 35579278 and PMID 29449567). The enzyme's abundance
and turnover belong to l09_calpain, which holds them as illustrative
amounts, so neither figure is applied here and no hours-to-T mapping is
invented; vinculin cleavage in endothelial cells under laminar flow,
the event's context, is likewise not calibrated.

Assumed. The rate. The paxillin component is reused unchanged, so this
cut runs at the same per-enzyme rate as talin and paxillin cleavage,
with no measured comparison between the three substrates carried here.
One head and one tail per intact vinculin, so the parent can be
reconstructed from intact plus either fragment lineage, as for paxillin.
Water buffered.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_capn2_pxn import PaxillinSplit
from runs.contributions.l01_vcl import free as vinculin
from runs.contributions.l09_calpain import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VinculinSplit(PaxillinSplit):
    source = (
        "R-HSA-9861485 with PMID 17596297 and PMID 19752040: calpain-2 "
        "with its small subunit and calcium cleaves vinculin, separating "
        "the head from the tail. The paxillin split component of "
        "l01_capn2_pxn is reused unchanged, including the 1 T transfer at "
        "unit enzyme it borrows from talin cleavage in l09_calpain and "
        "its one-of-each-fragment accounting. Assumed: an equal "
        "per-enzyme rate for this substrate, since no comparison between "
        "calpain's substrates in these units was found, and that only "
        "binding-competent vinculin is accessible, matching the cohort "
        "l01_vcl supplies. The protease is read and retained, so no "
        "protease-substrate complex is counted. Water buffered."
    )


# Declared and owned here: only the two fragments. The protease keeps its
# owner (l09_calpain, with its calcium gate and its own amounts) and the
# competent vinculin pool l01_vcl, whose file now carries the one policy
# for the several components that spend it.
head, tail = states = tuple(cell.stock(cytosol, name, U) for name in (
    "calpain_vcl_head", "calpain_vcl_tail",
))
parts: tuple[Component, ...] = (
    VinculinSplit(enzyme=active, intact=vinculin, first=head, second=tail,
                  ).named("l05b_capn2_cleaves_vinculin"),
)
# Compare a calcium pulse with calpastatin present or absent at matched
# vinculin: the protected alpha-catenin contacts in l01_vcl and the
# paxillin, talin, synemin and plakoglobin partners all lose competent
# vinculin as the fragments accumulate, and intact plus either fragment
# lineage still counts the parent. Illustrative: the rate is borrowed
# from the other calpain substrates.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
