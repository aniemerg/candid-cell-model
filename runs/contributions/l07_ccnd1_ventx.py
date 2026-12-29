"""VENTX with TCF7L2 takes the acetylated CCND1 promoter from beta-catenin.

R-HSA-8853956: expression of CCND1 is stimulated by CTNNB1:TCF4,LEF1
and inhibited by VENTX:TCF4,LEF1. Its references are PMIDs 10201372,
10318916 and 20028861.

The stimulating half is already here. Tetsu 1999 (PMID 10201372,
Nature) and Shtutman 1999 (PMID 10318916, PNAS) established CCND1 as a
beta-catenin and beta-catenin/LEF-1 target, and this cell carries that
arm: l09_taf1 acetylates the CCND1 promoter and hands it to Sp1,
l07_fos_sumo puts beta-catenin on the acetylated promoter and then
AP-1, with a reduced weight for the SUMO2-marked FOS:JUN pair, and
l05_sp3, l07_sp3_sumo, l07_hint1_ccnd1 and l07_hic1 add the Sp3,
HINT1-Sin3A and deacetylation routes. So the new part is the
inhibiting half, and that is what is built.

Measured, for the repressor. Gao 2010 (PMID 20028861, Cancer Res)
describes VentX as a lymphoid-enhancing factor and T-cell factor
associated transcription repressor and a putative tumour suppressor.
That is the molecular form the event names, a VENTX complex with the
TCF/LEF factor rather than VENTX alone, and a repressive direction. No
affinity, occupancy, element position or fold change is available from
it, so the rates below are borrowed.

Model. One VENTX takes one free nuclear TCF7L2, the pool l10_pias4_sumo
declares and SUMOylates, and the pair then takes one acetylated CCND1
promoter and holds it silent: the held state has no output component at
all, which is how this cell expresses a promoter that is occupied and
unproductive, as l04_myc_cebpa does for the silenced MYC slot. Both
contacts reuse the nucleosome reader of l07_hmgn3 at its 1/(U T)
capture and 2 T residence, the same values the beta-catenin and AP-1
contacts at this promoter use, so the activating and repressing routes
are compared on one form and only their occupancy differs.

Where the inhibition comes from, mechanically. The repressor competes
for the acetylated promoter itself, upstream of beta-catenin, so every
promoter it holds is one that cannot take beta-catenin and therefore
cannot take the FOS:JUN pair or produce CCND1 message. It also
competes for TCF7L2 with the PIAS4 SUMOylation route. That competition
is now allocated rather than over-drawn: the acetylated promoter had
four drawers, the Sp1 contact, Sp3, beta-catenin and this one, with no
sharing policy, so one was added in its owner l09_taf1 as part of this
change. Whether VENTX instead displaces a bound beta-catenin, or
recruits a corepressor as the TCF:TLE1 complex of l07_tle1 does, is not
resolved by the source: holding the substrate is the conservative
reading, and a displacement term would need a measured exchange.

Rates and amounts, all borrowed or assumed. VENTX is new to this cell,
declared here with one supply at zero, so it is absent by default, and
one loss at the 10 T free transcription factor lifetime this cell uses
for MNT, FOXA2 and KLF4. One VENTX per TCF7L2 and one pair per
promoter; no stoichiometry beyond association is reported. TCF4 and
LEF1, which the event names alongside, have no separate pools here,
so TCF7L2 stands for the family, as it does at the MYC and AXIN2
elements.

What another component sees. More VENTX means fewer acetylated CCND1
promoters available to beta-catenin, so less CCND1 message into the
pool that l04_pitx2 protects with HuR and translates into cyclin D1,
and so less cyclin D1 for the CDK4 pairing and the Thr286 route of
l09_ccnd1_t286. It also means less free TCF7L2 for PIAS4, and through
the shared promoter pool it interacts with the Sp1 and Sp3 contacts
and with the HINT1-Sin3A deacetylation that returns the promoter to
its unacetylated state.

Conditional on a context that supplies the repressor: VENTX starts
absent, so the CCND1 routes behave exactly as before this change in
the generic baseline. Compare a VENTX pulse with none at matched
beta-catenin and TCF7L2, and follow the acetylated promoter, the
beta-catenin and AP-1 states, CCND1 message and cyclin D1, and the
TCF7L2 that PIAS4 loses. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import l09_taf1 as locus
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pias4_sumo import tcf
from runs.nuclear_inventory import cell, nucleus


class VentxTcfPair(NucleosomeContact):
    source = (
        "PMID 20028861: VentX is a lymphoid-enhancing factor and T-cell "
        "factor associated repressor. One VENTX per TCF7L2. Borrow the "
        "1/(U T) capture and 2 T residence of the readers at this "
        "promoter. No affinity was reported."
    )


class VentxSilencing(NucleosomeContact):
    source = (
        "PMID 20028861 and the event's own direction. One pair per "
        "acetylated CCND1 promoter, held silent with no output, as "
        "l04_myc_cebpa holds the silenced MYC slot. Same borrowed "
        "1/(U T) capture and 2 T residence as the beta-catenin and AP-1 "
        "contacts here, so only occupancy differs. Whether VENTX instead "
        "displaces bound beta-catenin is unresolved."
    )


ventx, pair, silenced = (cell.stock(nucleus, key, U) for key in (
    "free_ventx", "ventx_tcf7l2", "ccnd1_h3ac_ventx_tcf7l2",
))
# VENTX is drawn by the pairing and by its loss, and the pair by its own
# release and by the promoter contact, so both get their one policy
# here. Free TCF7L2 keeps its policy in l10_pias4_sumo, and the
# acetylated promoter the one added for this change in l09_taf1. The
# silenced state is drawn only by its own release.
parts: tuple[Component, ...] = (
    pt.synthesis(ventx, 0 * U / T, source="Conditional nuclear VENTX supply, absent by default."),
    pt.degradation(ventx, 0.1 / T,
                   source="Borrow the 10 T free transcription factor lifetime of MNT, FOXA2 "
                          "and KLF4. Paired and promoter-bound VENTX is protected."),
    Access(pool=ventx).named("l07_free_ventx_access"),
    VentxTcfPair(reader=ventx, free=tcf, bound=pair).named("l07_ventx_tcf7l2_pair"),
    Access(pool=pair).named("l07_ventx_tcf7l2_access"),
    VentxSilencing(reader=pair, free=locus.marked, bound=silenced).named("l07_ccnd1_ventx_silencing"),
)
# No repressor and no silenced promoter at the start.
start: dict[Stock, Quantity] = {s: 0 * U for s in (ventx, pair, silenced)}
