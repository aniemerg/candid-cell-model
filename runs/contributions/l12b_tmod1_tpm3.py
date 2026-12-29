"""Which step makes tropomodulin-1 negative for TPM3: it holds the N-terminus.

P28289 (TMOD1) against P06753 (TPM3). PMID 8002995 (Sung and Lin 1994,
Biochem Biophys Res Commun 201:627-634) found that erythrocyte
tropomodulin binds the N-terminus of hTM5, the tropomyosin isoform of
the gamma-tropomyosin gene, that hTM5 had the highest affinity among
the isoforms tested, that tropomodulin inhibits tropomyosin
cooperativity and its binding to actin, and suggested it blocks
head-to-tail tropomyosin association. PMID 10871039 (Vera et al. 2000,
Arch Biochem Biophys 378:16-24) narrowed that site to residues 7 to 14
of the first N-terminal heptad repeats, with I7, V10 and I14 essential
and R12 contributing, and found that removing the first eighteen
residues abolished binding.

So the negative sign is occupancy of the tropomyosin N-terminus, and
the step is that a tropomyosin dimer caught there cannot do the two
things the first record says it stops doing: join head to tail with
the next dimer, and decorate actin. That occupancy is what is built
here, and like the first record describes it, the complex is a dead
end with no onward contact.

Already present, and what is distinct. The cell has tropomodulin's
other job. l01_tmod2 defines a pointed-end cap that masks three actin
subunits, l12_tmod1 reuses it for TMOD1 and owns that pool's supply
and loss, and l01_tmod3 adds the third isoform. Those modules treat
the end opportunities as already tropomyosin-decorated positions and
say so, adding no tropomyosin molecules of their own. None of them has
a contact with a tropomyosin dimer, which is the half of this
relationship that carries the negative sign, and that is what this
adds. The two contacts then compete for one TMOD1 pool: a molecule
holding a free dimer is not capping a filament end.

What changes for a downstream partner. The dimers are the skeletal
TPM3 cohort of l12_tnnt1, which that module's decoration step puts on
mature slow ACTA1 along with a slow troponin to make a blocked
segment, which its gate then opens with calcium. A dimer held by TMOD1
is one fewer blocked segment, so fewer permissive segments, and one
fewer exchangeable calcium taken out of the pool that SERCA competes
for. That is the inhibition of actin binding the record reports,
reached through the pools the cell already has. The head-to-tail
inhibition is represented as the same withholding rather than as a
separate polymer step, because the cell models decoration one segment
at a time and has no head-to-tail contact to block.

What is not claimed. Neither record gives a stoichiometry. The 1994
record says tropomodulin binds one end of the rod-like molecule, so
one TMOD1 per dimer is assumed and the two N-termini of a coiled coil
are treated as one site; that is the first thing to revise if a ratio
is measured. The residue-level map of the second record has no
counterpart in a cell that counts dimers, so it is recorded and not
modeled. The isoform preference, hTM5 highest among those tested, is
why this contact is given to the TPM3 cohort and not to the cardiac
TPM1 of l01_tpm1 or the l01_actc1 tropomyosin, and no affinity ratio
is invented from it. Erythrocyte tropomodulin is where the first
record's protein came from; the cohort here is the skeletal one the
cell has, which is a transfer and is flagged as one.

Units and provenance. Measured: the N-terminal contact, the isoform
preference and the inhibition of cooperativity and actin binding
(PMID 8002995); the residues 7 to 14 site (PMID 10871039). Borrowed:
1/(U T) association, the cell's standard two-body encounter scale, and
the 0.25/T release that l01_tmod2 and l12_tmod1 use for a tropomodulin
cap, so tropomodulin's residence is the same at both of its contacts
and a revision there reaches this one; two uses per T for a shared
pool from l09_turnover. Assumed: one dimer per TMOD1 and no onward
cargo. No affinity, copy number or erythrocyte measurement is
converted to U or T, and no second supply or loss is added for either
partner.

Illustrative comparison, not a prediction. With the slow skeletal
thin-filament pulse of l12_tnnt1 supplied, give TMOD1 at 0, 0.5 and
1 U and compare held dimers, free dimers, blocked and permissive
segments, calcium left for SERCA, and the pointed-end caps of
l12_tmod1 that the same TMOD1 would otherwise have formed. Then raise
the end opportunities to pull TMOD1 the other way. Implemented and
parse-checked only; not exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_tmod1 import free as tmod1
from runs.contributions.l12_tnnt1 import tpm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NTerminusOccupancy(Component):
    source = (
        "PMID 8002995 gives the N-terminal contact, the isoform "
        "preference and the inhibition of tropomyosin cooperativity "
        "and actin binding; PMID 10871039 gives residues 7 to 14 as "
        "the site. Neither gives a rate, an affinity or a ratio. "
        "Assume one tropomodulin per dimer, following the first "
        "record's one end of the rod, and borrow the 0.25/T release "
        "of the l01_tmod2 and l12_tmod1 cap so tropomodulin has one "
        "residence at both of its contacts, with the cell's standard "
        "1/(U T) two-body association. The complex has no onward "
        "contact on purpose: the record reports that the dimer stops "
        "joining head to tail and stops binding actin, so withholding "
        "it from decoration is the mechanism. Both partners return "
        "whole on release."
    )
    cap: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=association * cap * dimer,
                 per_cycle=[move(1, dimer, held), spend(1, cap)], publish_extent=True)
    leave = cycle(rate=off * held, per_cycle=[move(1, held, dimer), form(1, cap)])


held = cell.stock(cytosol, "tmod1_skeletal_tpm3_dimer", U)
parts: tuple[Component, ...] = (
    # Free TMOD1 keeps the single policy l12_tmod1 holds over it, and the TPM3
    # dimers keep the one this change adds to their owner l12_tnnt1; neither
    # gets a second policy, supply or loss here. The complex declared here has
    # one claim, its own release, so it needs none.
    NTerminusOccupancy(cap=tmod1, dimer=tpm, held=held).named("l12b_tmod1_tpm3_n_terminus"),
)
# Count one TMOD1 across free, this held state and the capped triplets of
# l12_tmod1, and one TPM3 dimer across free, held and the blocked and
# permissive segments of l12_tnnt1.
start: dict[Stock, Quantity] = {held: 0 * U}
