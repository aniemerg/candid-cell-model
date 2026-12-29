"""Only the soluble half of STMN3 traps tubulin: the Golgi pool is the
part of the cohort that is not buffering dimers.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q9NZ72 (UniProtKB 2026_04, STMN3, SCLIP): Golgi apparatus, growth cone,
axon and cytosol; GO:0015631 enables tubulin binding (IBA) and
GO:0005794 located_in Golgi apparatus (IDA). The tubulin term is
inferred by ancestor, so no STMN3-specific affinity is used here; the
Golgi term is the experimental one and is what this module adds to the
family mechanism already in this cell.

The trap itself is the family step this cell already carries: StathminTrap
in l10_stmn1, with the two-heterodimer complex of PMID 15825189 and the
suppression of polymerization its paralog arm cites (l01_stmn2,
PMID 18452648). Those rates are reused unchanged.

What is coded
-------------
The limiting item is the soluble, binding-competent fraction of the
cohort. STMN3 partitions reversibly between a Golgi-associated pool and
the cytosol, and only the cytosolic form takes two alpha/beta tubulin
heterodimers out of the soluble pool of l06_ift74. So the partition sets
how much of the same cohort can buffer tubulin, and buffering is what
every growth route in this cell sees: the BRSK1 capture of l05_brsk1,
the NME7 and NEDD1 rings of l01_nme7, l12_nedd1 and l12b_fam29a_nedd1,
the IFT74 traffic itself, and the STMN1 and STMN2 traps, which compete
for the same dimers. Each dimer is returned on release; none is
destroyed.

Approximations, stated
----------------------
Measured, and the reason for this module: STMN3 is at the Golgi. The
family's N-terminal membrane anchoring is what puts it there, and the
partition is the distinct step - l01_stmn2 absorbed the same membrane
route into a free-state loss term rather than resolving it, which is the
simplification improved here for this paralog.

Assumed: equal 0.25/T exchange each way, so half the cohort is soluble
at steady state. Nothing in the record gives a partition coefficient, a
palmitoylation rate or a Golgi residence, and this cell has no
palmitoyltransferase arm for STMN3, so the exchange absorbs acylation,
deacylation and membrane binding together. A measured partition, or the
l11_zdhhc15 route applied to this substrate, replaces it.

Borrowed: the 1/(U U T) two-dimer capture and 4 T residence, from
l10_stmn1 through l01_stmn2, unchanged, so the three stathmins compete
for tubulin on equal terms. Paralogs are reported to differ in tubulin
affinity; no such difference is invented here, and a measured STMN3
constant is what should replace the borrowed pair.

Assumed: turnover acts on the soluble form, borrowed from the paralog's
4 T free lifetime; the Golgi pool's own turnover is not resolved, and
full protection on the trap until release follows l01_stmn2.

Unknown, not zero: no STMN3 by default, through either pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_stmn1 import StathminTrap, soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SclipTrap(StathminTrap):
    source = (
        "Borrow the STMN1 1/(U² T) effective two-dimer capture and 4 T "
        "residence, as l01_stmn2 does, with full protection until "
        "release. No STMN3-specific affinity is reported or assumed."
    )


class GolgiPartition(Component):
    source = (
        "Q9NZ72 GO:0005794 located_in Golgi apparatus (IDA): part of the "
        "cohort is on membranes and is not available to bind tubulin. "
        "Assumed equal 0.25/T exchange each way, half soluble at steady "
        "state, absorbing acylation, deacylation and membrane residence, "
        "none of which the record times."
    )
    membrane: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    release = parameter(0.25 / T, nonnegative=True)
    capture = parameter(0.25 / T, nonnegative=True)
    detach = flow(source=membrane, target=cytosolic, rate=release * membrane,
                  publish_total=True)
    attach = flow(source=cytosolic, target=membrane, rate=capture * cytosolic)


membrane = cell.stock(cytosol, "golgi_stmn3", U)
free = cell.stock(cytosol, "soluble_stmn3", U)
bound = cell.stock(cytosol, "stmn3_tubulin_pair", U)
# The soluble pool is drawn by the trap, by return to the membrane and by
# its own loss, so its policy sits here with its declaration. The tubulin
# dimers keep theirs in l06_ift74.
parts: tuple[Component, ...] = (
    GolgiPartition(membrane=membrane, cytosolic=free).named("l12b_stmn3_golgi_partition"),
    SclipTrap(dimer=soluble, free=free, occupied=bound).named("l12b_stmn3_tubulin_trap"),
    Access(pool=free).named("soluble_stmn3_access"),
    synthesis(free, 0 * U / T, source="Optional binding-competent STMN3 pulse. Assumed."),
    degradation(free, 0.25 / T, source="Borrow the STMN2 free lifetime of 4 T."),
)
# At matched tubulin, vary the partition rates at a fixed cohort and
# compare the dimers left for the growth routes and for the STMN1 and
# STMN2 traps. Membrane plus soluble plus trapped counts the cohort, and
# each trapped unit holds two heterodimers.
start: dict[Stock, Quantity] = {membrane: 0 * U, free: 0 * U, bound: 0 * U}
