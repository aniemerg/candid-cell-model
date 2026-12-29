"""Q9BPY8. HOPX holds resident SRF sites and brings HDAC2 to them.

The packet's chaperone annotation does not concern this protein.
PMID 27708256 is about the Hsp70 cochaperone Hop (STIP1) and PMID
10811660 about p23, so no chaperone client is modeled. The supported
function is SRF antagonism, from mouse and zebrafish work:
PMID 12297045 (Chen 2002) and 12297046 (Shin 2002): Hop does not
bind DNA, binds SRF and lowers SRF-dependent transcription.
PMID 12975471 (Kook 2003): Hop forms a complex that includes HDAC2,
a mutant unable to recruit deacetylase activity is inactive, and
trichostatin A prevents the hypertrophy of Hop transgenic mice.
Borrowed across species. No rates or occupancies in the abstracts.

A supplied nuclear HOPX cohort takes accessible ACTA2 SRF sites of
l07_mkl1 into a silent state that MKL1, MRTFB, myocardin and ELK1
cannot use. The held site reversibly takes one free HDAC2 from the
pool that DAXX recruitment also draws on, and the recruited enzyme
removes shared K27 acetyl marks, returning sites to PRC2 and CREBBP
and lowering the acetylation that gates recruitment. Compare ACTA2
message, free HDAC2 and acetylated tails at matched MKL1 as HOPX
varies, with and without HDAC2 supply.

Assumed: HOPX reaches SRF already on DNA. Chen 2002 instead proposed
that Hop keeps SRF off DNA, which this occupancy does not resolve.
The smooth muscle ACTA2 footprint stands in for cardiac SRF targets.
Supply is zero by default. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_hdac2 import free as hdac2
from runs.contributions.l07_mkl1 import SrfContact, site
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3b import Sin3bErasure
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class HopSrfHold(SrfContact):
    source = (
        "PMID 12297045 and 12297046. Assume the same 1/(U T) accessible "
        "recruitment and 2 T dwell as the SRF cofactors, one HOPX per "
        "SRF dimer site, to isolate competition from affinity."
    )


class HopDeacetylaseRecruitment(BAF45Binding):
    source = "PMID 12975471. Match the DAXX and HDAC2 1/(U T) binding and 2 T residence."


class HopDeacetylation(Sin3bErasure):
    source = (
        "PMID 12975471 shows dependence on deacetylase activity, not a "
        "substrate. Borrow the l07_sin3b K27ac coefficient and the "
        "shared acetylated tails as an accessibility proxy, as l07_hdac2 "
        "does. Only recruited enzyme acts and it is retained. One "
        "acetate per hydrolysis, water buffered. No locus specificity."
    )


hopx, silent, recruited, acetate = states = tuple(cell.stock(nucleus, name, U) for name in (
    "nuclear_hopx", "acta2_srf_hopx", "acta2_srf_hopx_hdac2", "hopx_hdac2_acetate",
))
parts: tuple[Component, ...] = (
    synthesis(hopx, 0 * U / T, source="Optional nuclear HOPX cohort. Abundance not supplied."),
    degradation(hopx, 0.1 / T, source="Borrow the 10 T lifetime of unbound nuclear HDAC2 input."),
    RemodelerAccess(pool=hopx).named("l02b_nuclear_hopx_access"),
    RemodelerAccess(pool=silent).named("l02b_srf_hopx_access"),
    HopSrfHold(free=hopx, vacant=site, bound=silent, opened=ac.opened,
               closed=ac.closed).named("l02b_hopx_srf_hold"),
    HopDeacetylaseRecruitment(scaffold=silent, partner=hdac2,
                              assembled=recruited).named("l02b_hopx_hdac2_recruitment"),
    HopDeacetylation(catalyst=recruited, substrate=acetylated, available=unmarked,
                     product=acetate).named("l02b_hopx_hdac2_erasure"),
)
# Silent holds one HOPX and one SRF footprint. Recruited adds one
# HDAC2. Acetate counts hydrolyzed marks from this route only.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
