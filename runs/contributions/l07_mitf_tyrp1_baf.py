"""R-HSA-9825847. The same MITF-M and SWI/SNF pair at TYRP1.

Measured. de la Serna 2006 (PMID 16648630) is the shared reference
with the TYR event: MITF recruits SWI/SNF and the remodeller is
required for MITF-dependent expression of pigmentation genes.
Bertolotto 1998 (PMID 9700169, melanocytes) adds the factor side,
that MITF binds a CATGTG motif in the tyrosinase promoter and that
cAMP increases that binding, so MITF is the transducer for the cAMP
response at this gene battery. Reactome lists the same ARID1A,
ARID1B, DPF1, SMARCA2, SMARCC1 and SMARCD1 roster for this event, with
no stoichiometry, and adds PMID 19995375 and PMID 30515787. The
packet's hepatocyte abundances and 24 to 30 h half-lives for the
remodeller subunits are not used, for the reasons given in
l07_mitf_tyr_baf: wrong tissue for this promoter, and hours are not
mapped to T.

Not measured here: any rate, occupancy or fold at this promoter, and
whether TYRP1 and TYR differ in their requirement for the remodeller.

Why this is a second cohort and not a second mechanism. The classes
are imported unchanged from l07_mitf_tyr_baf, which resolved the TYR
promoter for the companion event: one MITF-M dimer binds, one free
SMARCA2 then docks as the remodeller, and only the remodelled state
templates. Nothing about the architecture is re-derived here. What
the second cohort adds is the competition, and that is the point of
the gene battery: TYR and TYRP1 now draw on the same MITF-M dimer of
l05_mitf and the same free SMARCA2 of l07_pbaf, so inducing one costs
the other, and both cost the PMEL enhancer, the CBP and EP300 writers
of MITF, and the nBAF, muscle BAF, esBAF and PBAF assemblies that
share the remodeller. Both also draw the shared Pol II completion
share and the shared ribosomes.

Borrowed. Everything the TYR cohort borrows, unchanged, since the
classes are the same: the l04_nkx28 1/(U T) capture and 2 T residence
for the dimer, the l07_hmgn3 reader contact for the remodeller, the
l04_mnt completion share, the shared message decay, and the 0.001 U
locus weight. Translation completion is scaled by mass on the
l04_cebpa convention, 35.9 kDa at 1/T against UniProt P17643 at 60.7
kDa, so 0.591/T, which is within a percent of the TYR value because
the two proteins are nearly the same size.

Assumed. The same lumping as for TYR: one dimer and one remodeller
per promoter, SMARCA2 standing for the whole roster, the unmodified
rather than the K206-acetylated dimer, and no output at all without
the remodeller. Equal locus weight and equal rates for the two genes,
which nothing here settles and which is the first thing to replace
if a ratio between them is wanted. TYRP1's melanosome itinerary,
its own zinc centre and the DHICA oxidase activity it carries have no
substrate in this cell, so the protein pool is where this stops, as
for tyrosinase.

Conditional on the same melanocyte-like nucleus: the cohort is
supplied here and both partners start where their own modules put
them, so nothing templates by default. Compare TYRP1 and TYR message
together at a fixed MITF-M dimer across free SMARCA2, which shows the
two genes competing, and watch the PMEL enhancer at the same time.
Count one dimer and one promoter per occupied state and one extra
SMARCA2 in the remodelled state. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l05_mitf as m, transcription as tx, translation as tr
from runs.contributions.l07_mitf_tyr_baf import (
    RemodellerContact, TyrosinaseOutput, TyrosinasePromoter,
)
from runs.contributions.l07_pbaf import RemodelerAccess, smarca2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


vacant, occupied, remodelled = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "tyrp1_promoter_vacant", "tyrp1_promoter_mitf_m", "tyrp1_promoter_mitf_m_smarca2",
))
message, inactive, engaged, protein = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "tyrp1_mrna", "tyrp1_inactive_mrna", "tyrp1_ribosomes", "new_tyrp1",
))
# As in l07_mitf_tyr_baf: the MITF-M dimer keeps its one policy in l05_mitf,
# free SMARCA2 its one in l07_pbaf with its supply and loss, and ribosomes
# theirs in translation. Only the MITF-occupied promoter declared here has two
# spenders, release and remodeller docking, so it is the one that takes a
# policy in this file.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=occupied).named("l07b_tyrp1_occupied_access"),
    TyrosinasePromoter(free=m.free, vacant=vacant, bound=occupied, opened=ac.opened,
                       closed=ac.closed).named("l07b_tyrp1_mitf_binding"),
    RemodellerContact(reader=smarca2, free=occupied,
                      bound=remodelled).named("l07b_tyrp1_remodeller_contact"),
    TyrosinaseOutput(productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, available=remodelled,
                     message=message).named("l07b_tyrp1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_tyrp1_message_decay"),
    # 537 aa, 60.7 kDa (UniProt P17643) on the l04_cebpa mass convention.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein,
                   turnover=(35.9 / 60.7) / T).named("l07b_tyrp1_translation"),
    degradation(protein, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no melanosome route is assigned."),
)
# One synthetic locus weight, equal to the TYR cohort's.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (occupied, remodelled, *cytosolic)},
}
