"""R-HSA-9824981. MITF-M needs a SWI/SNF remodeller at TYR.

Measured. de la Serna 2006 (PMID 16648630) and Keenen 2010 (PMID
21258399) establish that MITF recruits SWI/SNF and that the
remodeller is required for MITF-dependent expression of pigmentation
genes including tyrosinase, so occupancy by the factor alone does not
give output. Reactome lists the complex members for this event as
ARID1A, ARID1B, DPF1, SMARCA2, SMARCC1 and SMARCD1, with no
stoichiometry, and adds PMID 31123060 and PMID 25803486. The packet
also quotes hepatocyte abundances for ARID1A, ARID1B, SMARCA2 and
SMARCC1 at 0.6 to 1.7e4 copies per cell and non-dividing hepatocyte
half-lives of 24 to 30 h for ARID1A, SMARCA2 and SMARCC1. Neither is
used as a number here: those are hepatocyte values for a melanocyte
promoter, and hours are not mapped to T, which would in any case
duplicate the free-SMARCA2 loss l07_pbaf already owns.

Not measured here: any rate, occupancy or fold at this promoter, and
which ARID and DPF variant sits in the complex.

What is new, and what the requirement buys. The cell already runs
MITF-M in detail: l05_mitf owns the dimer, its K206 acetylated form,
the PMEL enhancer and its two occupancy states, l05_mitf_cbp and
l05_mitf_exit add the CBP contact and the phospho-dependent export,
and l07_mitf_sumo and l07_mitf_sirt1 add further marks. It also owns
a free SMARCA2 pool in l07_pbaf, drawn by the brain, muscle and
embryonic-stem BAF variants and by PBAF. MITF had no second target
gene and SMARCA2 had no MITF-dependent one. Here a TYR promoter
cohort takes one MITF-M dimer, the occupied promoter then takes one
free SMARCA2 as the remodeller, and only the remodelled state
templates TYR message, which is translated on the shared ribosomes.
Because output needs both, the promoter reports the conjunction the
two papers measured rather than factor occupancy alone.

What becomes limiting, and who sees it. The MITF-M dimer, which the
PMEL enhancer, the CBP and EP300 writers and the free-factor loss of
l05_mitf all draw on, so a TYR cohort takes PMEL output down with it.
Free SMARCA2, which the nBAF of l07_nbaf, the muscle BAF of l07_dpf3,
the esBAF routes and PBAF draw on, so a remodelled TYR promoter is
one remodeller those assemblies do not get; the SMARCA2 supply and
loss stay with l07_pbaf. Then the shared Pol II completion share and
the shared ribosomes.

Borrowed. The l04_nkx28 open-dependent 1/(U T) capture and 2 T
residence for the dimer at the promoter, matching the PMEL enhancer
scale of l05_mitf. The l07_hmgn3 reader contact, 1/(U T) and 2 T
residence, for the remodeller on the occupied promoter, as l07_samd1
and l07_chd6 use it for a second partner. The l04_mnt completion
share and background denominator, and the shared message decay.
Translation completion is scaled by mass on the l04_cebpa convention,
35.9 kDa at 1/T against UniProt P14679 at 60.4 kDa, so 0.594/T. The
0.001 U synthetic locus weight of l04_nkx28, and the 10 T
free-factor lifetime for the new protein.

Assumed. One dimer and one remodeller per promoter, with SMARCA2
standing for the whole six-member roster, which is the same lumping
l07_pbaf and the BAF variants already use. The unmodified dimer is
used rather than the K206-acetylated form, since nothing assigns the
mark to this promoter; the acetylated form is unknown here, not zero.
Occupancy without the remodeller gives no output at all, an upper
bound on a requirement measured as a loss of expression. Tyrosinase
is taken only as far as a translated protein: its ER and melanosome
itinerary, its copper loading and the DOPA oxidation it performs have
no substrate in this cell, so they are unknown, not zero, and the
protein pool is where this stops.

Conditional on a melanocyte-like nucleus: the promoter cohort is
supplied here, but the MITF-M dimer starts where l05_mitf puts it and
free SMARCA2 where l07_pbaf does, so nothing templates without the
factor. Compare TYR message and new tyrosinase, PMEL output, and the
nBAF and muscle BAF assemblies at a fixed dimer across free SMARCA2,
and again with the remodeller contact switched off, which separates
the factor requirement from the remodeller requirement. Count one
dimer and one promoter per occupied state and one extra SMARCA2 in
the remodelled state, all returned on release. Implemented and parsed
only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l05_mitf as m, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess, smarca2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class TyrosinasePromoter(PromoterBinding):
    source = (
        "R-HSA-9824981, PMID 16648630: MITF-dependent expression of "
        "tyrosinase. One MITF-M dimer per promoter. Borrow the l04_nkx28 "
        "open-dependent 1/(U T) capture and 2 T residence, matching the PMEL "
        "enhancer scale of l05_mitf. No constant is reported."
    )


class RemodellerContact(NucleosomeContact):
    source = (
        "PMID 16648630 and PMID 21258399: MITF recruits SWI/SNF and the "
        "remodeller is required for pigmentation-gene expression. One free "
        "SMARCA2 per occupied promoter, standing for the whole ARID1A, "
        "ARID1B, DPF1, SMARCA2, SMARCC1 and SMARCD1 roster. Borrow the "
        "l07_hmgn3 reader contact, 1/(U T) with 2 T residence."
    )


class TyrosinaseOutput(MNTTemplate):
    source = (
        "PMID 16648630, direction only, and only from the remodelled state, "
        "since factor occupancy alone does not give expression. Borrow the "
        "l04_mnt completion share per remodelled promoter."
    )


vacant, occupied, remodelled = nuclear = tuple(cell.stock(nucleus, key, U) for key in (
    "tyr_promoter_vacant", "tyr_promoter_mitf_m", "tyr_promoter_mitf_m_smarca2",
))
message, inactive, engaged, protein = cytosolic = tuple(cell.stock(cytosol, key, U) for key in (
    "tyr_mrna", "tyr_inactive_mrna", "tyr_ribosomes", "new_tyrosinase",
))
# The MITF-M dimer keeps its one policy in l05_mitf, free SMARCA2 its one in
# l07_pbaf together with its supply and loss, and ribosomes theirs in
# translation. Of the stocks declared here only the MITF-occupied promoter has
# two spenders, release and remodeller docking, so it takes a policy.
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=occupied).named("l07b_tyr_occupied_access"),
    TyrosinasePromoter(free=m.free, vacant=vacant, bound=occupied, opened=ac.opened,
                       closed=ac.closed).named("l07b_tyr_mitf_binding"),
    RemodellerContact(reader=smarca2, free=occupied,
                      bound=remodelled).named("l07b_tyr_remodeller_contact"),
    TyrosinaseOutput(productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, available=remodelled,
                     message=message).named("l07b_tyr_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l07b_tyr_message_decay"),
    # 529 aa, 60.4 kDa (UniProt P14679) on the l04_cebpa mass convention.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein,
                   turnover=(35.9 / 60.4) / T).named("l07b_tyr_translation"),
    degradation(protein, 0.1 / T,
                source="Borrow the 10 T free-factor lifetime; no melanosome route is assigned."),
)
# One synthetic locus weight; the factor and the remodeller are conditional.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (occupied, remodelled, *cytosolic)},
}
