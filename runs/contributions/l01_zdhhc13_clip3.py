"""Q8IUH4 zDHHC13 (HIP14L) and Q96DZ5 CLIP3. Vary Golgi zDHHC13 at
fixed zDHHC17 and compare CLIP3 palmitoylation, its delivery to the
plasma membrane and the AS160 engagement that follows (l12_clip3_acyl,
l11_ins_akt2), together with the palmitoyl-CoA left for the other
zDHHC17 clients.

PMID 26198635 (Lemonidis 2015, J Biol Chem 290:21939; binding assays
with recombinant ankyrin-repeat domains and cell lysates): the two
mammalian ankyrin-repeat S-acyltransferases, Golgi-localized zDHHC17
and zDHHC13, both recognize a conserved [VIAP][VIT]XXQP motif through
that domain, and CLIP3 is one of the proteins carrying it. The same
motif is carried by SNAP25, SNAP23, CSP and huntingtin, which this
cell models elsewhere (l11_zdhhc17, l02_dnajc5); those stay with their
owners.

Demonstrated: motif recognition by the zDHHC13 ankyrin repeats.
Not shown and not modeled: acyl transfer from zDHHC13 to CLIP3. The
paper separates substrate recruitment from S-acylation-independent
functions of the domain and reports binding only, so no transfer cycle
is written here. That is an unknown and not a zero: if zDHHC13 proves
to acylate CLIP3, this file is where the cycle belongs.

The consequence written here is availability. A CLIP3 held on
zDHHC13 is not in the unmodified Golgi pool that zDHHC17 acylates, so
raising zDHHC13 at fixed zDHHC17 lowers two-palmitate CLIP3 and its
surface delivery. The enzyme is retained and returned, so one zDHHC13
can hold many CLIP3 in turn. Assumed: 1:1 binding and both rates.
Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_clip3_acyl import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotifRecruitment(SkaPairing):
    source = (
        "PMID 26198635 gives the motif and the contact, no affinity "
        "and no cellular rate. Assumed 1/(U T) encounter and 2 T "
        "residence, the l01_ska2 scale, against the 1/(U U T) "
        "transfer step of l12_clip3_acyl, so at unit inputs holding "
        "and acylation are comparable and the split follows amounts."
    )


# Owned here: Golgi zDHHC13 and the CLIP3 it holds. Unmodified Golgi
# CLIP3 keeps its owner, l12_clip3_acyl; it gained a second consumer
# here, so its one policy was added there. The held state has one route
# out, release, and carries no policy.
enzyme = cell.stock(cytosol, "golgi_zdhhc13", U)
held = cell.stock(cytosol, "zdhhc13_clip3", U)
parts: tuple[Component, ...] = (
    MotifRecruitment(first=enzyme, second=cargo, pair=held).named("l01_zdhhc13_holds_clip3"),
    Access(pool=enzyme).named("l01_golgi_zdhhc13_access"),
    synthesis(enzyme, 0 * U / T, source=(
        "Optional Golgi zDHHC13 pulse, off by default. No Translation makes "
        "it yet. The brain-enriched amount is unknown and not zero."
    )),
    degradation(enzyme, 0.05 / T, source=(
        "Assume a 20 T free lifetime, as for the other optional Golgi "
        "factors. The only loss of zDHHC13. Held enzyme is protected."
    )),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U}
