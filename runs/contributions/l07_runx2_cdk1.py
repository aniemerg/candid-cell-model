"""Mitotic CDK1:cyclin B1 marks RUNX2, and nuclear PP1 takes the mark off.

R-HSA-9009282: CDK1 phosphorylates RUNX2, with CCNB1 given as the
catalyst group. Its references are PMIDs 17171635 and 16407259.

Measured. Rajgopal 2007 (PMID 17171635, J Cell Biochem, osteoblastic
Saos-2 cells released from mitotic inhibition) found a
phosphatase-sensitive mobility shift of RUNX2: the slowly migrating
hyper-phosphorylated form is immunoreactive with the CDK-related MPM2
antibody only in mitotic cells and converts to a faster migrating
hypo-phosphorylated form as cells complete mitosis; the conversion is
blocked by okadaic acid, which inhibits PP1 and PP2A, but not by
deltamethrin, which blocks PP2B; the mitotic phosphorylation is
sensitive to roscovitine and olomoucine; and RUNX2 interacts directly
with CDK1. Qiao 2006 (PMID 16407259, J Biol Chem, human bone marrow
endothelial cells) found RUNX2 coimmunoprecipitating with cyclin B1 in
mitotic cells, RUNX2 phosphorylated by recombinant cdc2 in vitro,
RUNX2 activity maximal at late G2 and M, and RUNX2 depletion delaying
both entry into and exit out of G2/M.

So two enzymes and two directions are established: the mitotic
CDK1:cyclin B1 pair writes the mark and a PP1 or PP2A activity, not
PP2B, removes it at mitotic exit. Both are built, each with one owner
here, and each spends or releases the material it should: one ATP per
mark, one free phosphate on removal.

Molecular forms. The kinase is the nuclear mitotic CCNB1:CDK1 pair of
l04_rnmt_t77, which l06_ireb2 supplies and which that file shuttles in
and out of the nucleus; it is read and retained, never consumed, so
the same pair still marks RNMT Thr77. The phosphatase is the nuclear
PPP1CA:PNUTS holoenzyme of l04_pnuts, the one nuclear PP1 species this
cell has; it too is read and retained. Choosing PNUTS-bound PP1 is a
substitution the source does not make, since okadaic acid cannot
distinguish PP1 from PP2A or one holoenzyme from another, and the
nuclear PP2A species of l09_lcmt1 and l09_nosip would do as well. It
is a replaceable choice of which okadaic-acid-sensitive activity acts.
The substrate is the nuclear RUNX2 of l09_runx2_skp2, whose sharing
policy sits with l09_smurf1. The mark is counted as one per molecule,
pooling the several residues the mobility shift implies, because
neither abstract assigns sites.

What distinguishes the changed form, and what is unresolved. The
hyper-phosphorylated species is held here as its own state, so while
it exists it is not available to the partners that draw free nuclear
RUNX2: the SMAD1:SMAD4 complex of l04_runx2_smad1, the SP7 pair of
l05_sp7, the HEY1 complex of l04_runx2_hey1, the GSK3B complex of
l07_gsk3b_runx2 and the SKP2, SMURF1 and FBXL15 routes that tag it.
Mitotic RUNX2 therefore becomes unavailable to its partners and
returns to them at mitotic exit, when PP1 removes the mark. That is
the conservative reading: neither abstract says whether the mark
raises or lowers DNA binding, and Qiao's finding that RUNX2 activity
is maximal in late G2 and M argues the opposite, that the mitotic form
is the active one. Taking that view would instead make the marked form
the competent partner and the unmarked one idle. The direction is the
one real unknown in this change, it is not zero, and it is the first
thing to resolve from the full papers; holding the form apart at least
makes the two species and their material balance explicit, which is
what the event itself asserts.

Rates, all borrowed or assumed. Marking at 1/(U**2 T) against unit
kinase, substrate and ATP, the modification scale l04_rnmt_t77 uses
for the same kinase on RNMT, so the two substrates of one enzyme are
compared on one form. Removal at 1/(U T) against unit phosphatase, the
dilute scale this cell uses for nuclear enzyme contacts; no rate for
either reaction was found, and the kinase inhibitor and okadaic acid
results give direction and enzyme class only, not kinetics. Protons
and water are buffered, and no separate mitotic timing is claimed: the
cycle runs whenever the nuclear pair is present, which is the only
sense in which this is mitotic here.

Compare matched RUNX2 with the mitotic pair absent and present at
fixed nuclear PP1, and follow the two RUNX2 forms, the partners that
lose the marked one, nuclear ATP and the phosphate released.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_pnuts as phosphatase, l04_rnmt_t77 as mitotic, l10_exchange as energy
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class MitoticMark(Component):
    source = (
        "PMIDs 17171635 and 16407259: RUNX2 interacts with CDK1, "
        "coimmunoprecipitates with cyclin B1 in mitotic cells and is "
        "phosphorylated by cdc2, and the mark is removed at mitotic exit "
        "by an okadaic-acid-sensitive PP1 or PP2A activity but not by "
        "PP2B. One pooled mark per molecule, one ATP spent and one free "
        "phosphate released. Borrow the 1/(U**2 T) modification scale "
        "l04_rnmt_t77 uses for the same kinase on RNMT and a 1/(U T) "
        "dilute removal. Both enzymes are retained. No rate was found."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    writing = parameter(1 / (U * U * T), nonnegative=True)
    erasing = parameter(1 / (U * T), nonnegative=True)
    write = cycle(
        rate=writing * kinase * plain * atp,
        per_cycle=[move(1, plain, marked), move(1, atp, adp)],
        publish_extent=True,
    )
    erase = cycle(
        rate=erasing * phosphatase * marked,
        per_cycle=[move(1, marked, plain), form(1, phosphate)],
        publish_extent=True,
    )


marked = cell.stock(nucleus, "runx2_mitotic_phospho", U)
# Nuclear RUNX2 keeps its one sharing policy with l09_smurf1, the
# mitotic CCNB1:CDK1 pair its declaration and shuttling in
# l04_rnmt_t77, the PPP1CA:PNUTS holoenzyme its own in l04_pnuts, and
# the adenine nucleotides and the cytosolic phosphate pool theirs with
# their owners. Both enzymes are read and retained, so neither gains a
# draw. The marked form is drawn only by its own removal.
parts: tuple[Component, ...] = (
    MitoticMark(kinase=mitotic.pair, phosphatase=phosphatase.active, plain=runx2, marked=marked,
                atp=energy.atp_c, adp=energy.adp_c,
                phosphate=phosphate_c).named("l07_runx2_cdk1_mitotic_mark"),
)
# No marked RUNX2 at the start.
start: dict[Stock, Quantity] = {marked: 0 * U}
