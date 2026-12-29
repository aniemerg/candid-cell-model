"""RUNX1 joins the TAL1:E47 core complex and both leave their own jobs.

R-HSA-8956568: RUNX1 binds the core TAL1 complex. Its references are
PMIDs 27137657, 25043025, 22897851 and 21571218.

Measured, and in normal haematopoiesis. Tijssen 2011 (PMID 21571218,
Dev Cell) mapped simultaneous GATA1/2, RUNX1, FLI1 and SCL/TAL1
binding genome-wide in megakaryocytes and used the overlap to identify
haematopoietic regulators, so RUNX1 and TAL1 occupy their targets
together in a normal differentiating cell. Sanda 2012 (PMID 22897851,
Cancer Cell) places RUNX1 inside the TAL1 complex of the core
regulatory circuit, in T-cell acute lymphoblastic leukaemia; what is
taken from it is the complex composition, not the leukaemic circuit,
and no mutant or fusion form is built. PMID 27137657 (Hoang 2016) is a
review chapter and PMID 25043025 (Kwiatkowski 2014) is a CDK7
inhibitor study, cited as such. Between them they give composition and
co-occupancy, and no affinity, residence time, stoichiometry beyond
one of each, or direction at any single element.

So this file forms the complex and assigns it no transcriptional
effect. l07_tal1 already resolves the TAL1:E47 heterodimer, with the
GATA1, LMO2 and LDB1 complement treated as permissive, its occupancy
of the EPB42 site and the CoREST-repressed alternative; the core
complex this event names is that heterodimer, and the new step is one
free nuclear RUNX1 joining it. Giving the joint complex its own
weight at EPB42 would be an invention: the sources show the two
factors at shared targets, not a measured output from this promoter.
A promoter where RUNX1 and TAL1 both act is the natural next step and
needs a target that has both inputs.

What becomes limiting and what sees it. Both partners are contested
and both keep their one policy with their owners. The TAL1:E47
heterodimer of l07_tal1 is otherwise taken by the EPB42 site, so each
RUNX1-joined dimer is one fewer occupied site, less protein 4.2 and
less of the membrane assembly it feeds into ANK1 and SLC4A1, and one
fewer site available for CoREST repression in the same file and for
the CBFA2T3 route of l07_cbfa2t3. Free nuclear RUNX1 of
l05_runx1_notch4 is otherwise taken by the EP300 pair of
l04_runx1_ep300, the junction route of l04b_tjp1_runx1 and, since
l07_runx1_phf6, by PHF6, so this complex competes with all three.
Whichever of the two is supplied less limits the step, and in the
generic baseline both are absent, which makes the question moot until
a pulse supplies them.

Rates, borrowed. One RUNX1 per heterodimer at the 1/(U T) capture and
2 T residence of the nucleosome readers in l07_hmgn3, the same values
l07_tal1 uses for its own contacts, so the complex is formed on the
form this cell already uses for one-to-one nuclear associations.
Neither protein turns over here, and the complex is drawn only by its
own release, so it needs no policy of its own.

Compare matched TAL1, E47 and RUNX1 with this association off and on,
and follow the complex, the EPB42-occupied and repressed sites, protein
4.2, and the RUNX1 that EP300, TJP1 and PHF6 lose. Implemented and
parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_runx1_notch4 import factor as runx1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_tal1 import pair
from runs.nuclear_inventory import cell, nucleus


class Runx1TalContact(NucleosomeContact):
    source = (
        "R-HSA-8956568 with PMIDs 21571218 and 22897851: RUNX1 occupies "
        "targets together with SCL/TAL1 and sits in the TAL1 complex. "
        "One RUNX1 per TAL1:E47 heterodimer, at the 1/(U T) capture and "
        "2 T residence l07_tal1 uses for its own contacts. No affinity "
        "was reported, and the complex is given no output because the "
        "sources show co-occupancy rather than a direction here."
    )


held = cell.stock(nucleus, "runx1_tal1_e47", U)
# Free RUNX1 keeps its policy in l05_runx1_notch4 and the TAL1:E47
# heterodimer its own in l07_tal1; both are only drawn here. The
# complex is drawn by its own release alone, and neither protein turns
# over in this file.
parts: tuple[Component, ...] = (
    Runx1TalContact(reader=runx1, free=pair, bound=held).named("l07_runx1_tal1_e47_contact"),
)
# No complex at the start.
start: dict[Stock, Quantity] = {held: 0 * U}
