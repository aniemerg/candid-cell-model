"""R-HSA-5578717. BCDIN3D methylates pre-miR-145 away from Dicer.

Measured. Xhemalce 2012 (PMID 23063121, Cell; recombinant enzyme in
vitro, breast cancer cells in vivo) identifies BCDIN3D as the
methyltransferase that O-methylates the 5' monophosphate that Drosha
leaves on a pre-miRNA, and shows it phospho-dimethylates pre-miR-145
both in vitro and in vivo. The dimethylated hairpin is processed less
well by Dicer in vitro, and depleting BCDIN3D lowers pre-miR-145 and
raises mature miR-145 in those cells, which suppresses their
tumorigenic phenotypes. Two methyl groups per hairpin is the measured
stoichiometry in the word dimethylates, and it is what distinguishes
this reaction from the single methyl this enzyme puts on histidine
tRNA.

Not measured here: any rate or constant, how much Dicer processing is
reduced, and whether the mark is ever removed.

What is new. l04_bcdin3d already holds active cytosolic BCDIN3D with
its own supply and loss, but uses it only on the 5' monophosphate of
histidine tRNA, following PMID 28119416, and says so: it puts that
chemistry in place of the ribose modification the annotation
suggested. Its other measured substrate, the one this event is
about, was missing. l04_dicer holds active DICER1 cutting pre-let-7
into a duplex and a discarded loop. This change puts a pre-miR-145
hairpin between them. The enzyme spends two nuclear SAM for two SAH
and moves the hairpin into a dimethylated pool that Dicer does not
take, so only the unmethylated hairpin is cut, into a duplex and a
loop on the l04_dicer pattern.

What becomes limiting, and who sees it. Active BCDIN3D, which the
histidine tRNA route of l04_bcdin3d already draws on, so the two
substrates now compete for one enzyme; that route counts both the G34
and Q34 carriers, and methylating hairpins slows their labelling.
The SAM pool, shared with every other methyltransferase in this cell
and debited twice per hairpin here rather than once. Active DICER1,
shared with pre-let-7 and the MIR9-3 route, so a hairpin cohort that
is still unmethylated takes Dicer away from them while a methylated
one does not. The hairpin itself is what changes over time: more
enzyme means more of it sits in the dimethylated pool and less mature
duplex appears, which is the direction the depletion experiment
measured from the other side.

Borrowed. The l04_bcdin3d single-site transfer scale, 1/(U U T) at
unit enzyme and donor, applied here to the first of the two methyl
groups with the second taken as fast and not resolved, so one event
moves one hairpin and two donors. The l04_dicer 1/(U T) association
and 1/T cleavage, unchanged. The 0.5/T clearance that
runs.contributions.translation uses for inactive messages, applied
to the dimethylated hairpin at a fifth of that, since the measured
effect of the mark is that the precursor accumulates.

Assumed. One enzyme per hairpin and complete exclusion of the
dimethylated form from Dicer, which is an upper bound on a reduction
measured in vitro, not an abolition. The enzyme is read and retained,
as a catalyst. The hairpin arrives through an optional input that
lumps MIR145 transcription and Drosha cropping and defaults to zero,
because this cell has no MIR145 locus; replacing it with a real locus
on the l05_mir93_locus pattern is the obvious next step. Guide strand
selection and AGO2 loading are not resolved, so this stops at the
duplex, which is where l04_dicer also stops for let-7. No demethylase
is assigned, so the mark is terminal apart from clearance. The breast
cancer context of the in vivo work is not imposed on the cell.

Conditional on a cell that makes the hairpin: the input defaults to
zero and the dimethylated pool starts empty, so nothing changes
unless pre-miR-145 is supplied. Supply the hairpin and compare the
dimethylated pool, the duplex, histidine tRNA labelling, free SAM and
Dicer occupancy at high and low active BCDIN3D. Count one hairpin in
each of the free, dimethylated, Dicer-bound and duplex states, and
two methyl groups and two SAH per methylation. Implemented and parsed
only, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions import l04_bcdin3d as writer, l04_dicer as dicer, l07_kmt2a as donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HairpinInput(Component):
    source = (
        "Optional cytosolic pre-miR-145, lumping MIR145 transcription, Drosha "
        "cropping and export. Zero by default, since this cell has no MIR145 "
        "locus. Replace with a locus on the l05_mir93_locus pattern."
    )
    hairpin: Stock = reads_amount(U)
    rate = parameter(0 * U / T, nonnegative=True)
    arrive = flow(source=external("implicit_nucleotides"), target=hairpin,
                  rate=rate, publish_total=True)


class PhosphoDimethylation(Component):
    source = (
        "R-HSA-5578717, PMID 23063121: BCDIN3D phospho-dimethylates the 5' "
        "monophosphate of pre-miR-145, and the dimethylated hairpin is a "
        "poorer Dicer substrate. Two SAM for two SAH per hairpin, measured "
        "stoichiometry. Borrow the l04_bcdin3d 1/(U U T) transfer at unit "
        "enzyme and donor for the first methyl, with the second taken as "
        "fast and not resolved. The enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    hairpin: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * hairpin * sam,
        per_cycle=[move(1, hairpin, marked), move(2, sam, sah)],
        publish_extent=True,
    )


class Mir145Processing(Component):
    source = (
        "Q9UPY3. Only the unmethylated hairpin is taken, following PMID "
        "23063121. Borrow the l04_dicer 1/(U T) association and 1/T cleavage "
        "unchanged, and count enzyme and precursor together until release. "
        "DICER1 keeps its one allocation policy in l04_dicer, so none is "
        "declared here even though this is a second user of that enzyme."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    duplex: Stock = reads_amount(U)
    loop: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=association * precursor * enzyme,
        per_cycle=[spend(1, precursor), spend(1, enzyme), form(1, complexed)],
    )
    cleave = cycle(
        rate=cleavage * complexed,
        per_cycle=[spend(1, complexed), form(1, enzyme), form(1, duplex), form(1, loop)],
        publish_extent=True,
    )


class MarkedHairpinClearance(Component):
    source = (
        "PMID 23063121 shows the precursor accumulates when the enzyme is "
        "present, so give the dimethylated hairpin a slow exit. Take a fifth "
        "of the 0.5/T inactive-message clearance of runs.contributions."
        "translation, that is 20 T. No demethylase is assigned."
    )
    marked: Stock = reads_amount(U)
    clearance = parameter(0.1 / T, nonnegative=True)
    clear = flow(source=marked, target=external("rna_fragments"),
                 rate=clearance * marked, publish_total=True)


class HairpinAccess(Component):
    source = (
        "Methylation and Dicer capture both request the free hairpin, so its "
        "owner publishes one proportional allocation above a finite ceiling, "
        "as elsewhere in this cell."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


hairpin, marked, complexed, duplex, loop = states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "pre_mir145", "pre_mir145_dimethyl", "dicer1_pre_mir145",
        "mir145_duplex", "mir145_discarded_loop",
    )
)
# Active BCDIN3D keeps its supply, loss and accounting in l04_bcdin3d, active
# DICER1 its one policy in l04_dicer, and the SAM and SAH pools theirs with
# l07_kmt2a. Both enzymes are read and retained here, not spent as material.
# Of the stocks declared here only the free hairpin has two spenders,
# methylation and Dicer capture, so it is the one that takes a policy.
parts: tuple[Component, ...] = (
    HairpinAccess(pool=hairpin).named("l07b_mir145_hairpin_access"),
    HairpinInput(hairpin=hairpin).named("l07b_mir145_input"),
    PhosphoDimethylation(enzyme=writer.active, hairpin=hairpin, marked=marked,
                         sam=donor.sam, sah=donor.sah).named("l07b_mir145_dimethylation"),
    Mir145Processing(enzyme=dicer.active, precursor=hairpin, complexed=complexed,
                     duplex=duplex, loop=loop).named("l07b_mir145_dicer"),
    MarkedHairpinClearance(marked=marked).named("l07b_mir145_marked_clearance"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
