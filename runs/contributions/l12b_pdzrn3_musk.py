"""Which step makes PDZRN3 negative for MuSK: ubiquitin-driven uptake.

Q9UPQ7 (PDZRN3) against O15146 (MUSK). PMID 17576800 (Lu et al. 2007,
J Cell Biol 177:1077-1089; cultured myotubes with gain and loss of
function, and transgenic mice overexpressing PDZRN3 in skeletal
muscle) identifies PDZRN3 as a synapse-associated E3 ubiquitin ligase
that sets the surface level of MuSK. It reports that PDZRN3 binds
MuSK and promotes its ubiquitination, that the effect needs the
ubiquitin ligase domain, that the fall in surface MuSK comes about
through accelerated endocytosis, that this regulation contributes to
MuSK-driven acetylcholine receptor clustering, and that overexpressing
PDZRN3 in muscle disrupts junction growth and maturation.

So the negative step is not proteolysis. The record attributes the
loss of surface receptor to faster uptake and does not report
lysosomal or proteasomal turnover, so the internal pool built here is
a terminal destination with no degradation route, and the docstring of
l09_pdzrn3 makes the same reservation for its own receptor: no
receptor proteolysis and no permanent signal termination are inferred.

Already present, and what is distinct. The ligase is in the cell:
l09_pdzrn3 owns the active PDZRN3 pool, its supply and its loss, and
builds its FZD4 route, where a ubiquitin package is spent on
receptor-bound DVL3 and the receptor is taken up. MuSK is in the cell
too: l02_agrn_lrp4 holds preassociated surface LRP4:MuSK pairs and
their agrin ternaries, and l05_musk dimerizes the ternaries, primes
them, docks DOK7 and recruits CRK. What no module has is the contact
between the two, which is this whole relationship. This adds it on the
same shape the FZD4 route uses, with one difference the record
requires: PDZRN3 binds MuSK itself, so there is no scaffold protein
in between and the ligase docks on the receptor pair directly.

What another component sees. Every pair taken up is one fewer at the
surface for agrin to bind in l02_agrn_lrp4, so fewer ternaries, and
through them fewer MuSK dimers, fewer primed dimers, less DOK7 docked
and less CRK recruited in l05_musk, which is where that module sends
its output to BCAR1. Agrin that would have been captured stays free
for the laminin-211 anchoring of l02_agrn_laminin and for dystroglycan
in l02_agrn_dag1. That chain is this cell's version of the AChR
clustering the record measured: the receptor subunits exist here
(l01_chrnd, l11_chrne) but no rapsyn-dependent clustering step does,
so the consequence stops at the MuSK output and is not carried further
than the cell can carry it. Each uptake also spends one ubiquitin
donor package from the shared pool that the FZD4 route and the other
ligases draw on, so PDZRN3 competes with itself across its two
substrates.

Catalyst retained. The ligase docks, and it is returned when the pair
is taken up, so a small amount can clear many receptors; what the
fixed, optional ligase supply of l09_pdzrn3 absorbs is any synaptic
induction of PDZRN3, which this file does not add a second time.

Units and provenance. Measured: the MuSK contact, the ubiquitination,
the requirement for the ligase domain, the accelerated endocytosis and
the fall in surface MuSK, and the AChR clustering and junction
phenotypes (PMID 17576800). Borrowed: the 1/(U T) association and
0.5/T release and the 1/(U^2 T) lumped ubiquitination and uptake of
the l09_pdzrn3 FZD4 sorting step, reused so the ligase acts at one
scale on both substrates and a revision there reaches both; two uses
per T for a shared pool from l09_turnover; the allocation of surface
pairs added to l02_agrn_lrp4 by this change. Assumed: one ligase and
one donor package per pair, and that the whole pair leaves the surface
when its MuSK is taken up, which the record supports for MuSK and
leaves open for the LRP4 travelling with it. No rate, affinity,
surface density or mouse measurement is converted to U or T.

Illustrative comparison, not a prediction. With the agrin and receptor
pulse of l02_agrn_lrp4 and l05_musk supplied, give active PDZRN3 at 0,
0.5 and 1 U and compare surface pairs, ternaries, primed dimers, CRK
recruited, free agrin and the internal pool; the raised case stands
for the muscle overexpression. Then withhold the donor package to
separate binding from the ligase activity the record showed is needed.
Implemented and parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_agrn_lrp4 import pair as surface
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_pdzrn3 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuskSorting(Component):
    source = (
        "PMID 17576800 gives a direct PDZRN3:MuSK contact, "
        "ubiquitination that needs the ligase domain, and loss of "
        "surface receptor through faster endocytosis, with no rate or "
        "affinity. Reuse the l09_pdzrn3 FZD4 sorting scales: 1/(U T) "
        "association, 0.5/T release and 1/(U^2 T) for one package "
        "committed and uptake together. Unlike that route there is no "
        "scaffold between ligase and receptor, which is what the "
        "direct contact requires. One ligase and one donor package per "
        "pair. The ligase is returned on uptake, so it is catalytic. "
        "The internal pool is terminal: no proteolysis, recycling or "
        "permanent signal termination is inferred, following the same "
        "reservation l09_pdzrn3 states for FZD4."
    )
    receptor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    dock = cycle(rate=association * receptor * enzyme,
                 per_cycle=[move(1, receptor, docked), spend(1, enzyme)])
    release = cycle(rate=off * docked,
                    per_cycle=[move(1, docked, receptor), form(1, enzyme)])
    sort = cycle(rate=transfer * docked * package,
                 per_cycle=[move(1, docked, internal), spend(1, package), form(1, enzyme)],
                 publish_extent=True)


docked = cell.stock(cytosol, "pdzrn3_lrp4_musk", U)
internal = cell.stock(cytosol, "internal_ub_lrp4_musk", U)
parts: tuple[Component, ...] = (
    # The docked state is claimed by its own release and by sorting, so it
    # takes the one policy of this file. Surface pairs keep the policy this
    # change adds to l02_agrn_lrp4, the ligase and the donor package keep
    # theirs with l09_pdzrn3 and l09_fem1a, and no stock gains a second
    # supply or loss here. The internal pool has no claim on it at all.
    Access(pool=docked).named("l12b_pdzrn3_musk_access"),
    MuskSorting(receptor=surface, enzyme=active, docked=docked, package=donor,
                internal=internal).named("l12b_pdzrn3_musk_sorting"),
)
# Count one LRP4 and one MuSK in each surface pair, docked state, agrin
# ternary, dimer of l05_musk and internal unit, and one PDZRN3 in each docked
# state alongside its free pool and the FZD4 route.
start: dict[Stock, Quantity] = {docked: 0 * U, internal: 0 * U}
