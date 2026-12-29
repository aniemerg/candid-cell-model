"""PAQR3 anchors the SCAP:SREBP2 complex too, so the two SREBPs compete
for one Golgi scaffold.

UniProtKB 2026_04 pairs PAQR3 Q6TCH7 with SREBF2 Q12772, on PMID 26311497
-- the same reference l11_paqr3 already cites for PAQR3 anchoring
SCAP-SREBP at the Golgi and enhancing its processing. That module built
the SREBP1 arm: Golgi SCAP:SREBP1 is captured on a PAQR3 site, cleaved by
site-1 protease at twice the unanchored rate, and the N-terminal chain
joins the shared MBTPS2-accessible pool while SCAP returns. The SREBP2
arm was missing, even though SREBP2 is the isoform the annotation names
and the one l07_srebp2 runs all the way to nuclear PCSK9 and LDLR output.

What each partner does in the assembly. PAQR3 is the Golgi-membrane
scaffold and contributes no catalysis: it holds one SCAP:SREBP2 complex
in place so that MBTPS1 reaches the site-1 cleavage more readily, which
is the enhanced processing the reference reports. SCAP is the escort that
brought the precursor out of the ER and is released at the first cut for
another round, and SREBP2 is the substrate whose N-terminal chain is
freed. The anchored state holds one of each, so it is counted in the
PAQR3, SCAP and SREBP2 precursor totals at once.

How occupancy changes an activity and another demand for the same
partner. Both, through one pool. The scaffold is the shared
`available_paqr3` that l11_paqr3 declares, supplies and allocates, so
every site holding a SREBP2 complex is one the SREBP1 arm cannot use:
raising Golgi SREBP2 at fixed PAQR3 slows SREBP1 processing and the LDLR
translation that depends on it, and the reverse. The activity it changes
is the site-1 cleavage rate on the complex it holds, which feeds the
`site1_cleaved_srebp2` pool that l07_srebp2 carries on through site-2
cleavage to mature nuclear SREBP2, and from there to PCSK9 transcription
and LDLR sorting. The Golgi precursor itself is the second shared demand:
the unanchored release route of l07_srebp2 and this capture now draw on
the same `golgi_srebf2_scap`, which had no allocation policy for two
demands, so one is added in its owner l11_insig1 -- the counterpart of the
`golgi_srebp1_capture` policy l11_paqr3 declared for the SREBP1 precursor.
So PAQR3 does not create processing, it redistributes it between the two
isoforms and, at saturating scaffold, accelerates whichever it holds.

Quantities. Measured: none at this scale; PMID 26311497 is a cell-biology
study of anchoring and processing with no rate transferable here, and no
abundance accompanied the pairing. Borrowed, unchanged from the SREBP1
arm so the two isoforms meet the scaffold on identical terms and the
outcome is set by how much of each precursor arrives: the 1/(U T) unit
encounter, the 2 T release, and the doubled site-1 cleavage rate that
l11_paqr3 takes as twice the unanchored l07_srebp1_release value, with
water buffered and no change to the second cut or to carrier return.
Assumed: that PAQR3 treats the two isoforms alike. The reference does not
compare them, and equal handling is what makes the competition for the
scaffold a fair test rather than a built-in preference; a real preference
would shift the balance without changing the structure here. Limiting
cases: the sterol and INSIG control of ER exit stays entirely with
l11_insig1 and l02_insig2, so this acts only on precursor that has
already arrived at the Golgi; nothing here represents PAQR3's reported
effects on protein phosphorylation, which the UniProt entry also lists;
and the anchored complex is not retired, so a run that supplies precursor
without scaffold turnover will hold it. Implemented without execution on
an illustrative U,T scale; silent without Golgi PAQR3.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_srebp1_release as s
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.contributions.l07_srebp2 import membrane
from runs.contributions.l11_insig1 import golgi2
from runs.contributions.l11_paqr3 import AnchoredProcessing, scaffold


class Srebp2Anchoring(AnchoredProcessing):
    source = (
        "Q6TCH7 PMID 26311497, the same reference l11_paqr3 cites for "
        "PAQR3 anchoring of SCAP-SREBP at the Golgi and enhanced "
        "processing, applied to the SREBF2 cohort the UniProt pairing "
        "names. Reuse that component's rates unchanged -- one scaffold "
        "site, 1 T unit encounter, 2 T release and twice the "
        "l07_srebp1_release site-one cleavage rate -- so neither "
        "isoform is given a preference the reference does not report. "
        "The first cut returns one SCAP and hands the N-terminal chain "
        "to the site-1-cleaved SREBP2 pool l07_srebp2 carries on, so "
        "the second cut and nuclear entry are untouched."
    )


# One PAQR3, one SCAP and one SREBP2 precursor in the anchored state.
anchored = golgi_stock("paqr3_scap_srebp2")
parts: tuple[Component, ...] = (
    # Release back to the free precursor and site-1 cleavage both draw on the
    # anchored complex. The scaffold keeps paqr3_access from l11_paqr3 and the
    # Golgi precursor gets its policy in its owner l11_insig1 with this change.
    Access(pool=anchored).named("l11b_paqr3_srebp2_processing"),
    Srebp2Anchoring(scaffold=scaffold, precursor=golgi2, anchored=anchored,
                    protease=s.s1p, product=membrane,
                    carrier=s.precursor.scap).named("l11b_paqr3_srebp2_anchoring"),
)
start: dict[Stock, Quantity] = {anchored: 0 * U}
