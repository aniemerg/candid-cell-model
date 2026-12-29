"""RUNX2 and RB1 pair in the nucleoplasm and load promoters together.

Reactome R-HSA-8985460 (release 99, nucleoplasm): RUNX2 binds RB1.
Thomas et al. 2001 (Mol Cell 8:303, PMID 11545733): pRb physically
interacts with CBFA1 (RUNX2), and its association with
osteoblast-specific promoters depends on CBFA1. Abstract only. No
affinity or stoichiometry beyond one to one is taken.

Already present. RB1 joins RUNX2 that already sits on the BGLAP
promoter or the COL1A1 OSE2 site (l04_bglap_runx2_rb1,
l04_col1a1_runx2_rb1). Free nuclear RUNX2 is drawn by SCF-SKP2,
SP7 and HEY1, and available RB1 by E2F3 promoters and CDKs.

Model. One RUNX2 and one RB1 form a soluble pair and separate
again. The pair binds a vacant BGLAP or OSE2 site in one step and
gives the same RUNX2:RB1 promoter state as stepwise joining. That
state can now also leave as a pair.

What limits. RUNX2 is the limiting partner: it is an optional
pulse against a standing RB1 pool. Pairing withholds RB1 from
E2F3 promoter masking, so E2F3 output rises a little as the pair
forms, and withholds RUNX2 from SKP2 docking, SP7 pairing and the
HEY1 hold for its stay. The pair gives promoters a second loading
route, so coactivated BGLAP and COL1A1 output rises faster at the
same totals. Count the pair in RUNX2 and RB1 totals.

Assumed. Unit contact and 2 T lifetime for the pair, and the
RUNX2 promoter contact values for the pair. Only unphosphorylated
available RB1 pairs. The paired RUNX2 is exempt from SKP2 docking,
an assumption about access, not evidence. No tested behavior is
claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_bglap_runx2_rb1 as bone, l04_col1a1_runx2_rb1 as collagen
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class SolublePairing(BAF45Binding):
    source = (
        "R-HSA-8985460, PMID 11545733. One RUNX2 and one RB1. Assume "
        "1/(U T) contact and 2 T lifetime. No measured affinity."
    )


class PairLoading(PromoterBinding):
    source = (
        "PMID 11545733: promoter association of pRb depends on RUNX2. "
        "Assume the pair uses the RUNX2 contact, open chromatin gating, "
        "1/(U T) capture and 2 T residence."
    )


pair = cell.stock(nucleus, "runx2_rb1", U)
parts: tuple[Component, ...] = (
    SolublePairing(scaffold=runx2, partner=rb1, assembled=pair).named("l04_runx2_rb1_pairing"),
    *(PairLoading(free=pair, vacant=vacant, bound=paired, opened=ac.opened,
                  closed=ac.closed).named(f"l04_runx2_rb1_{label}_loading")
      for label, vacant, paired in (
          ("bglap", bone.vacant, bone.paired), ("col1a1", collagen.vacant, collagen.paired))),
    # Separation and two promoter loadings draw the pair. The vacant
    # and paired promoter states have their policies in the two
    # promoter modules. RUNX2 and RB1 keep their owners' policies.
    RemodelerAccess(pool=pair).named("l04_runx2_rb1_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
