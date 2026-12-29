"""NPAS4:ARNT2 on BDNF promoter I adds an activity-dependent transcript.

Reactome R-HSA-9644879 (release 99, nucleoplasm): NPAS4:ARNT2 binds
the BDNF gene promoter. Pruunsild et al. 2011 (J Neurosci 31:3295,
PMID 21368041), cultured cortical neurons carrying the human BDNF
gene or its promoter constructs, depolarised: an asymmetric
E-box-like element, the PasRE, lies in human BDNF promoter I, and
binding of that element by the bHLH-PAS transcription factors ARNT2
and NPAS4 is crucial for neuronal activity-dependent transcription
from promoter I. The abstract gives no affinity, occupancy or fold
change.

A separate promoter of the same gene. The BDNF promoter already in
the cell is the methylated promoter IV cohort of l07_mecp2, shared
with the CaRF contact of l07_carf and the SIN3A and SMRT docks. The
PasRE is in promoter I, so this file declares its own promoter
cohort rather than competing for that one, and writes into the same
shared BDNF message. One gene, two promoters, one transcript pool.

Stocks. ARNT2 had none and is declared here, with one supply and one
loss, and nowhere else; its supply is zero by default, as for the
cortical CaRF of l07_carf. NPAS4 is not declared here, because the
cell already makes it: the REST-repressible NPAS4 element of
l07_rest_npas4 templates the message and l06_npas4 translates it into
new NPAS4 against miR-224 capture. That pool is what pairs here, with
rapid nuclear arrival of the translated factor assumed, as elsewhere
in this cell.

Model. One translated NPAS4 and one ARNT2 form a reversible
heterodimer, the bHLH-PAS pair the paper identifies. The dimer takes one promoter I
equivalent with the MeCP2-like contact values l07_carf uses, and
both return on release. Only the occupied promoter transcribes, at
twice the background completion share, since the measured point is
that occupancy of this element is what makes transcription from
promoter I activity dependent; an unoccupied promoter I is given no
basal output here.

What its output feeds. The message is the existing BDNF transcript,
so its decay, translation into chains, the mature dimer and the
TrkB-dependent route are all unchanged and simply see more: more
BDNF means more occupied TrkB pairs, more PLCG1 phosphorylation
against the FLT1 and FGFR1 claims on that pool, and more of the S6
marking that follows. Because the message is shared, promoter I
output adds to whatever promoter IV gives, so NPAS4 can raise BDNF
even while MeCP2 holds promoter IV repressed. Sum vacant and
occupied for promoter I, and count each dimer once in NPAS4 and
ARNT2 totals.

Assumed. One NPAS4 and one ARNT2 per dimer and one dimer per
promoter, with the 1/(U T) encounter and 2 T residence of the other
BDNF contacts; the element and its occupancy are measured, the
rates are not. The doubled weight is a direction from the
depolarisation experiments, not a measured ratio. Depolarisation and
calcium entry are not represented here, so the activity dependence
enters through whatever drives the NPAS4 element of l07_rest_npas4:
REST occupancy there and miR-224 capture in l06_npas4 now reach BDNF
promoter I through this pair. CREB, which the same paper places at
this gene, and the other bHLH-PAS partners of ARNT2 are not assigned
here: unknown, not zero. A 10 T lifetime for free ARNT2 follows other
free nuclear factors and dimerised ARNT2 is exempt; NPAS4 keeps
whatever loss its own module gives it.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l06_npas4 import protein as npas4
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_mecp2 import message
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PasPairing(NucleosomeContact):
    source = (
        "R-HSA-9644879; PMID 21368041: the bHLH-PAS factors ARNT2 and "
        "NPAS4 bind the PasRE. Assume a 1:1 heterodimer with the "
        "1/(U T) encounter and 2 T residence of other nuclear pairs. No "
        "measured affinity."
    )


class PasReContact(TeadOccupancy):
    source = (
        "PMID 21368041 for the element in promoter I. One dimer per "
        "promoter equivalent. Borrow the MeCP2-like 1/(U T) capture and "
        "2 T dwell that l07_carf uses at this gene."
    )


class PromoterOneOutput(Component):
    source = (
        "PMID 21368041, direction only: occupancy of the PasRE is "
        "crucial for activity-dependent transcription from promoter I. "
        "Assume twice the background completion share on occupied "
        "promoters and no basal output from vacant promoter I. The "
        "ratio is assumed. Processing and export are implicit."
    )
    bound: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    output = flow(source=external("implicit_nucleotides"), target=rna,
                  rate=ac.elongation.turnover * pol * gain * bound / (actb + aldh2 + 1 * U),
                  publish_total=True)


arnt2, dimer, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_arnt2", "npas4_arnt2", "bdnf_promoter_i_npas4_arnt2",
))
vacant = cell.stock(nucleus, "bdnf_promoter_i", U)
# The shared BDNF message keeps its one decay in l07_mecp2; this module
# only adds to it. Translated NPAS4 gains its first draw here and a
# second in l04_npas4_arntl, so its one policy is added in its owner's
# file, l06_npas4. Dimerisation and loss draw free ARNT2, and
# separation and promoter contact draw the dimer, so those two policies
# are owned here. Promoter I and the occupied state are each drawn by
# one component. NPAS4 keeps its declaration and start in l06_npas4.
parts: tuple[Component, ...] = (
    synthesis(arnt2, 0 * U / T, source="Optional neuronal ARNT2 input, zero by default."),
    degradation(arnt2, 0.1 / T, source="Assume the same 10 T free lifetime. Dimerised ARNT2 is exempt."),
    PasPairing(reader=arnt2, free=npas4, bound=dimer).named("l04_npas4_arnt2_pairing"),
    PasReContact(factor=dimer, site=vacant, occupied=occupied).named("l04_bdnf_pasre_contact"),
    PromoterOneOutput(bound=occupied, pol=ac.productive, actb=tx.actb_available,
                      aldh2=tx.aldh2_available, rna=message).named("l04_bdnf_promoter_i_output"),
    RemodelerAccess(pool=arnt2).named("l04_free_arnt2_access"),
    RemodelerAccess(pool=dimer).named("l04_npas4_arnt2_access"),
)
start: dict[Stock, Quantity] = {vacant: 0.001 * U, **{s: 0 * U for s in states}}
