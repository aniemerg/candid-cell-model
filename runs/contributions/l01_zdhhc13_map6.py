"""Q8IUH4 zDHHC13 and Q96JE9 MAP6. Vary neuronal MAP6 at fixed
zDHHC13 and CLIP3 and compare how much zDHHC13 is left to hold CLIP3,
and through that the CLIP3 that zDHHC17 palmitoylates and delivers to
the plasma membrane (l01_zdhhc13_clip3, l12_clip3_acyl).

PMID 26198635 (Lemonidis 2015, J Biol Chem 290:21939) lists MAP6
among the proteins carrying the conserved [VIAP][VIT]XXQP motif that
the ankyrin repeats of zDHHC17 and zDHHC13 recognize, alongside CLIP3,
SNAP25, SNAP23, CSP and huntingtin. Demonstrated: motif recognition.
Assumed: 1:1 binding and the rates, which are the ones the CLIP3
branch uses, so the two clients compete on equal terms and the split
follows their amounts.

What this cohort does and does not do. Modeled: MAP6 occupies
zDHHC13, so a cell with more MAP6 leaves less zDHHC13 to withhold
CLIP3, and more CLIP3 reaches zDHHC17. That is the whole of its
effect here. Not modeled: acyl transfer from zDHHC13 to MAP6, which
the paper does not show, and the microtubule binding and cold
stability that MAP6 is known for, which this cell has for the
paralog MAP6D1 (l12_map6d1) and not for MAP6. Both are unknowns and
not zeros; a later file can give MAP6 its lattice route and this
holding term will still apply.

Optional neuronal cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_zdhhc13_clip3 import MotifRecruitment, enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MapMotifRecruitment(MotifRecruitment):
    source = (
        "The CLIP3 values of l01_zdhhc13_clip3 unchanged: 1/(U T) "
        "encounter and 2 T residence, both assumed. PMID 26198635 "
        "reports no affinity difference between motif carriers that "
        "could justify separating them."
    )


# Owned here: free neuronal MAP6 and the zDHHC13-held form. Golgi
# zDHHC13 keeps its owner, l01_zdhhc13_clip3, and its policy there
# (l01_golgi_zdhhc13_access), under which this capture competes with
# the CLIP3 capture and with the enzyme's loss. The held state has one
# route out, release, and carries no policy.
free = cell.stock(cytosol, "neuronal_free_map6", U)
held = cell.stock(cytosol, "zdhhc13_map6", U)
parts: tuple[Component, ...] = (
    MapMotifRecruitment(first=enzyme, second=free, pair=held).named("l01_zdhhc13_holds_map6"),
    Access(pool=free).named("l01_neuronal_map6_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional neuronal MAP6 pulse, off by default. No Translation makes "
        "it yet. The amount is unknown and not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Assume the 20 T free lifetime this file's neighbors use. The only "
        "loss of MAP6. Held MAP6 is protected."
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
