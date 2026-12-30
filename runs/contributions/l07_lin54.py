"""Couple LIN54 partner choice and NF-Y import to Golgi cyclin B2.

Q6MZP7 PMID 27465258 supports LIN54 recognition of CHR elements.
PMID 22064854 identifies DREAM and B-MYB-MuvB at the human CCNB2
CHR in distinct phases. PMID 12909359 supports three NF-Y sites.
Model the licensed subset with one limiting nuclear NF-Y trimer,
other contacts permissive. Compare supplied phase-specific partner
sets, without using CDK1 as a cell-cycle switch.

At 0.001 U sites vary limiting LIN54 with B-MYB and NF-Y available.
Follow new CCNB2, CDK1 partition and GM130 phosphorylation. Count
one LIN54 in each MuvB state and one trimer in each occupied site.
The repressor set represents competent p130-E2F4-DP distinct from
the free multiciliogenesis cohort. Only coactivated sites contribute
to the late increment. Assume rapid Golgi localization and keep
direct cyclin delivery off. Existing free cyclin turnover applies.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ccnb2 import cyclin
from runs.contributions.l02_nfyc import trimer
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class ChrAssembly(BAF45Binding):
    source = "Use reversible 1/(U T) encounter and 2 T dwell. Assume NF-Y first and partner choice last."


lin, rest, core, myb, pocket, site, primed, bound, silent, active = nuclear = tuple(
    cell.stock(nucleus, key, U) for key in (
        "free_lin54", "lin9_lin37_lin52_rbbp4", "muvb", "free_mybl2", "dream_p130_e2f4_dp_sets",
        "ccnb2_chr", "ccnb2_nfy", "ccnb2_nfy_muvb", "ccnb2_dream", "ccnb2_mmb",
    )
)
message, inactive, busy = cyt = tuple(cell.stock(cytosol, key, U) for key in (
    "ccnb2_mrna", "ccnb2_inactive", "ccnb2_ribosomes",
))
parts: tuple[Component, ...] = (
    PromoterBinding(free=trimer, vacant=site, bound=primed, opened=ac.opened,
                    closed=ac.closed).named("ccnb2_nfy_contact"),
    *(ChrAssembly(scaffold=x, partner=y, assembled=z).named(f"ccnb2_assembly_{i}")
      for i, (x, y, z) in enumerate(((rest, lin, core), (primed, core, bound),
                                     (bound, pocket, silent), (bound, myb, active)))),
    *(RemodelerAccess(pool=s).named(f"ccnb2_site_access_{i}")
      for i, s in enumerate((core, trimer, primed, bound))),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=active, message=message).named("ccnb2_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("ccnb2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=cyclin).named("translate_ccnb2"),
    # Free MYBL2 gained a source with the MYBL2 gene of l04_mybl2_npm1,
    # so it needs a loss. One owner, here with the stock.
    degradation(myb, 0.1 / T, source=(
        "Assume a 10 T lifetime for free MYBL2, the value other free "
        "nuclear factors use. Promoter-bound and ZMYM2-held MYBL2 is exempt.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}

parts = (*parts, *shared_draws(active))
