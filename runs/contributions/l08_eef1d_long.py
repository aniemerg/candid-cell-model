"""P29692-2. Nuclear eEF1BdeltaL lets NRF2 start the HMOX1 precursor.

GO:0000978, PMID 21597468: the long splice isoform is nuclear, binds
heat-shock element oligonucleotides in vitro, sits on the HSE of the
HO1 promoter in vivo, binds NRF2 through its amino-terminal domain,
and its knockdown fully blocks NRF2-dependent HO1 induction. The
canonical exchange isoform stays the cytosolic eef1d of l06_eef1b.
The two share no stock here because no common message or splicing
choice is modeled.

The defined transcript is HMOX1. l04_star_pap.precursor had no
source. An acetylated NFE2L2-MAFG dimer from l07_mafg takes a finite
HMOX1 element, one eEF1BdeltaL joins it, and only that state gives
Pol II weight to the nuclear precursor. Star-PAP cleavage, tailing,
export and XRN2 already follow. Compare precursor, TUT1 held away
from U6 and dimer left for NQO1, ME1 and IDH1 elements, across
eEF1BdeltaL supply at fixed dimer and HMOX1 sites.

Limiting case from the knockdown: an element without the factor
gives no output. Cooperation with HSF1 at other HSE genes and the
heat dependence in GO:0034605 are left out. Count one dimer per
occupied or induced site and one factor per induced site. Sites,
dimer and factor are optional inputs. Implemented without execution,
illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l07_chd6 as n, transcription as tx
from runs.contributions.l04_nrf_me1 import NrfElement
from runs.contributions.l04_star_pap import precursor
from runs.contributions.l07_mafg import pair
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HmoxElement(NrfElement):
    source = (
        "PMID 21597468 places the factor and NRF2 at the HO1 promoter "
        "without occupancy or rates. Borrow the NQO1-like 1/(U T) "
        "capture, common open fraction and 2 T residence."
    )


class LongDeltaContact(n.NqoContact):
    source = (
        "PMID 21597468 amino-terminal domain binds NRF2. Assumed: one "
        "factor per dimer-occupied element, 1/(U T) association and "
        "2 T residence as for the CHD6 contact at NQO1. The adjacent "
        "HSE contact is absorbed into this one step."
    )


class HmoxOutput(n.NqoOutput):
    source = (
        "Borrow the shared Pol II completion share, one weight per "
        "induced site. The product is the unprocessed nuclear "
        "precursor, not an exported message."
    )


factor, site, occupied, induced = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_eef1d_long", "hmox1_inducible_site", "hmox1_nfe2l2_mafg",
    "hmox1_nfe2l2_mafg_eef1d_long"))
parts: tuple[Component, ...] = (
    HmoxElement(free=pair, vacant=site, bound=occupied, opened=ac.opened,
                closed=ac.closed).named("l08b_hmox1_mafg"),
    LongDeltaContact(reader=factor, free=occupied, bound=induced).named("l08b_hmox1_eef1d_long"),
    HmoxOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=induced, message=precursor).named("l08b_hmox1_output"),
    # Element release and factor capture draw on occupied, capture and
    # loss on the free factor. The dimer keeps its l07_mafg policy.
    Access(pool=occupied).named("l08b_hmox1_occupied_access"),
    Access(pool=factor).named("l08b_eef1d_long_access"),
    synthesis(factor, 0 * U / T, source="Optional isoform 2 supply, no message modeled."),
    degradation(factor, 0.1 / T, source="Assume a 10 T lifetime while off the element."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
