"""An apposed NRXN3(SS4+)-cerebellin-2 complex holds postsynaptic GluD1
and moves surface GluA1 into the endosomal pool.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q9HDB5 (UniProtKB 2026_04, NRXN3): GO:0030545 contributes_to signalling
receptor regulator activity (IDA, isoform Q9HDB5-1) and GO:0099557
involved_in trans-synaptic signalling by trans-synaptic complex,
modulating synaptic transmission (IDA, Q9HDB5-1), both from
PMID 34135511.

PMID 34135511 (Dai, Patzke, Liakath-Ali, Seigneur, Sudhof 2021,
Nature 595:261-265; cultured and slice mouse hippocampal neurons, with
a 2025 erratum): binding of presynaptic neurexin-cerebellin complexes
to postsynaptic GluD1 controls glutamate receptor activity without
affecting synapse numbers. Neurexin-1-cerebellin-2 and
neurexin-3-cerebellin-2 complexes regulate NMDA and AMPA receptors
respectively through distinct postsynaptic GluD1 effector signals. The
specificity is encoded by the alternatively spliced splice site 4 (SS4)
sequence of the presynaptic neurexin; the postsynaptic arm is carried by
conserved GluD1 cytoplasmic motifs of 5-13 residues. Minimal GluD1
constructs holding only the N-terminal cerebellin-binding domain and the
C-terminal cytoplasmic domain, joined by an unrelated transmembrane
segment, fully control NMDA and AMPA receptor levels, so the GluD1
ligand-binding domain is not part of this route.

PMID 31005376 (Dai, Aoto, Sudhof 2019, Neuron 102:993-1008; conditional
knockin mice, hippocampal synapses, with a 2024 erratum) gives the sign
and the selectivity used here: SS4 inclusion in presynaptic neurexin-3
suppressed AMPA-receptor-mediated but not NMDA-receptor-mediated
responses, without altering synapse density, and presynaptic
overexpression of neurexin-3-beta SS4+, but not SS4-, reproduced it.
Neurexin-2 SS4 had no effect on either receptor, which is why the
NRXN2-beta cohort of l02_nrxn2 is left out of this route.

PMID 21410790 (Matsuda and Yuzaki 2011) is the basis, reused from
l12b_cbln1_nrxn2, for requiring the SS4 insert on the neurexin before a
cerebellin bridge forms at all.

What is coded
-------------
This cell is taken as the postsynaptic partner, the side PMID 34135511
assigns to GluD1. The apposed NRXN3(SS4+)-CBLN2 complex is an external
contact boundary with no dynamics for the second cell, exactly as the
opposing NLGN1 site budget of l02_nrxn2 is. It binds the free surface
GluD1 of l05_grid1, and the bridged receptor then drives surface GluA1
of l08_gria1 into that module's own endosomal pool, from which its
AmpaReturn recycling can bring it back. So the change another component
sees is a smaller surface GluA1 tetramer pool: less sodium and calcium
entry through the GluA1 channel, less PRRT1 occupancy in l12_prrt1, and
a smaller substrate pool for the AKAP150 route of l12_akap5_gria1.
Receptors are conserved across the pools throughout and the bridged
GluD1 is retained, not consumed.

The sibling module l12b_cbln1_nrxn2 models the opposite, presynaptic
half with CBLN1 on this cell's own surface NRXN2-beta. The two are
deliberately not joined: joining this cell's own neurexin to its own
GluD1 would be a cis contact no source here supports, which is the same
boundary that module drew. No pool is shared between them, and no CBLN2
of this cell is declared, since the cerebellin on this route is secreted
by the partner neuron.

Approximations, stated
----------------------
Assumed: a bridged GluD1 is held in its own state and so leaves the free
surface pool that l05_grid1 counts for GABA and D-serine occupancy. The
two sites are in fact separate domains - PMID 34135511 shows the
ligand-binding domain is dispensable for this route - so this
understates ligand occupancy by the bridged fraction. Tracking the
N-terminal and ligand-binding domains as independent states is the
replacement.

Borrowed: the bridge rates come from CerebellinCapture in
l12b_cbln1_nrxn2, which assumed a 1/(U T) encounter rate and a 10 T mean
residence for a cerebellin bridge. Neither is measured, and neither
paper above reports kinetics for the GluD1 arm.

Assumed: the retrieval coefficient, one tenth of the
AKAP150-calcineurin retrieval scale of l12_akap5_gria1, so a bridge
shifts the surface-endosomal split over tens of T rather than within
one. The measured quantity in PMID 31005376 is a steady-state response
amplitude, not a rate, so the coefficient absorbs the whole GluD1
cytoplasmic effector arm: motif recognition, the unidentified effector
and the endocytic step. Unknown, not zero: there is no apposed complex
by default.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l08_gria1 as ampa
from runs.contributions.l05_grid1 import free as grid1_free
from runs.contributions.l12b_cbln1_nrxn2 import CerebellinCapture
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeltaOneBridge(CerebellinCapture):
    source = (
        "PMID 34135511: one apposed neurexin-cerebellin complex per "
        "postsynaptic GluD1 amino-terminal domain (measured as a "
        "trans-synaptic complex in mouse hippocampal neurons; the "
        "stoichiometry per receptor subunit is assumed to be one). "
        "Rates borrowed unchanged from l12b_cbln1_nrxn2: 1/(U T) "
        "encounter and 0.1/T release, both assumed there, absorbing "
        "cleft diffusion and complex orientation. Fields keep that "
        "class's names: receptor is free surface GluD1, hexamer is the "
        "apposed NRXN3-CBLN2 complex, held is the bridged receptor. "
        "insert is 1 when the apposed neurexin-3 carries the SS4 insert "
        "(PMID 21410790, PMID 31005376) and 0 when it does not; "
        "intermediate values scale the encounter rate and do not create "
        "a separate insert-free subpool."
    )


class DeltaOneRetrieval(Component):
    source = (
        "PMID 34135511 and PMID 31005376: the bridged GluD1 lowers "
        "postsynaptic AMPA receptor responses through its cytoplasmic "
        "motifs, with synapse number unchanged. Measured in sign and in "
        "receptor selectivity only. Assumed 0.1/(U T), one tenth of the "
        "l12_akap5_gria1 retrieval scale, and assumed that the whole "
        "effect lands on trafficking of assembled surface tetramers "
        "rather than on open probability, which is left unchanged. The "
        "receptor goes to the endosomal pool of l08_gria1, so its own "
        "recycling returns it. The bridged GluD1 is retained."
    )
    bridged: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    remove = parameter(0.1 / (U * T), nonnegative=True)
    retrieve = cycle(
        rate=remove * bridged * surface,
        per_cycle=[move(1, surface, internal)],
        publish_extent=True,
    )


# As in l02_nrxn2 and l12b_cbln1_nrxn2, cytosol indexes the membrane face
# and the contact state; no separate cleft compartment is declared.
# Complexes presented by the partner neuron, an external input. This cell
# secretes no CBLN2 and expresses no presynaptic NRXN3 here, so the
# amount is supplied, not made.
apposed = cell.stock(cytosol, "apposed_nrxn3_cbln2", U)
bridged = cell.stock(cytosol, "grid1_nrxn3_cbln2", U)
# grid1_free keeps its one share policy in l05_grid1 and gria1_surface
# its one Access policy in l08_gria1. Neither gets a policy here.
parts: tuple[Component, ...] = (
    DeltaOneBridge(receptor=grid1_free, hexamer=apposed, held=bridged).named(
        "l12b_nrxn3_cbln2_grid1_bridge"),
    DeltaOneRetrieval(bridged=bridged, surface=ampa.surface,
                      internal=ampa.internal).named("l12b_nrxn3_grid1_glua1_retrieval"),
)
# Compare equal GluD1 and GluA1 cohorts with and without an apposed
# complex pulse, and at insert 1 against insert 0, which should leave the
# surface GluA1 split where it was. Free plus bridged GluD1 is fixed, as
# is free plus bridged apposed complex, and the three GluA1 tetramer
# pools of l08_gria1 still sum to their starting total.
start: dict[Stock, Quantity] = {apposed: 0 * U, bridged: 0 * U}
