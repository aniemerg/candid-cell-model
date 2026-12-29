"""NCOA1 brings EP300 to the coactivated ABCA1 promoter.

Reactome R-HSA-9029561 (release 99, nucleoplasm): NCOA1 recruits
EP300 to the ABCA1 promoter. Huuskonen et al. 2004 (Arterioscler
Thromb Vasc Biol 24:703, PMID 14764426): the role of the p160
coactivator complex in the activation of liver X receptor. The
abstract gives the coactivator complex and its part in LXR
activation, not an affinity, a stoichiometry, an occupancy or a
rate.

The step after the one already built. l07_abca1_lxr_ligand takes the
oxysterol-held ABCA1 gene, releases its NCOR1 and lets one free
NCOA1 coactivate it, and that state writes the ABCA1 message of
l04_abca1_ppara. The p160 coactivator does its work by bringing an
acetyltransferase, which is this event and the next link in the
chain.

Reused stocks, nothing new. The substrate is the NCOA1-coactivated
ABCA1 state of l07_abca1_lxr_ligand. Free EP300 is the pool of
l07_auts2, which the AUTS2:PRC1.3 recruitment and its H3K27
acetylation, the MITF and PMEL docks, the GLI3 contact, the SREBF1
RORE coactivation, SUMO handling and the RUNX1 pair all draw on. The
message and its downstream route stay with l04_abca1_ppara.

Model. One free EP300 joins the coactivated promoter through a
policy-free contact, and both return on release. The state carrying
the acetyltransferase writes the ABCA1 message at twice the share of
the coactivated state without it, the usual illustrative increment,
so the promoter has a graded output: silent while NCOR1-held,
basal when coactivated, higher with p300.

What changes. ABCA1 message rises with free EP300, so more
transporter reaches the surface through the ER insertion route of
l04_abca1_ppara and more phosphatidylcholine and sterol move onto
nascent HDL, which l04_apoa1_ppara lipidates. Each promoter holding
p300 is one acetyltransferase withheld from H3K27 acetylation and
from every other dock, so the ABCA1 gene competes with the enhancer
mark for the same enzyme. Sum the site, the PPARA and NCOR1 states,
the oxysterol states, the coactivated state and this one for the
gene.

Assumed. One EP300 per coactivated promoter with the 1/(U T) contact
and 2 T residence used for other coactivator contacts, and twice the
weight for the p300-bearing state: the recruitment is measured, the
ratio is not. No acetylation reaction is written for the recruited
enzyme: its substrate at this promoter is not resolved, unknown
rather than zero, so the effect is carried by the template weight.
The p160 complex's other members are not separated from NCOA1.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_abca1_ppara as gene, transcription as tx
from runs.contributions.l04_fabp1_ppara import Coactivation
from runs.contributions.l07_abca1_lxr_ligand import coactive
from runs.contributions.l07_auts2 import p300
from runs.nuclear_inventory import cell, nucleus


class P300Recruitment(Coactivation):
    source = (
        "R-HSA-9029561; PMID 14764426: the p160 coactivator complex "
        "activates LXR, bringing EP300. One EP300 per coactivated "
        "promoter. Assume the 1/(U T) contact and 2 T residence of "
        "other coactivator contacts. No measured affinity."
    )


class AcetylatedOutput(Component):
    source = (
        "PMID 14764426, direction only. Assume twice the share of the "
        "coactivated state without p300, the illustrative increment used "
        "elsewhere in this cell. The ratio is assumed."
    )
    bound: Stock = reads_amount(U)
    pol: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=gain * ac.elongation.turnover * pol * bound / (actb + aldh2 + 1 * U),
                   publish_total=True)


acetylated = cell.stock(nucleus, "abca1_lxr_25hc_ncoa1_ep300", U)
# Free EP300 keeps its policies with its owners and this module adds
# none. The coactivated promoter gains a second draw here, so its one
# policy is added in its owner's file, l07_abca1_lxr_ligand. This state
# is drawn only by its own release.
parts: tuple[Component, ...] = (
    P300Recruitment(reader=p300, free=coactive, bound=acetylated).named("l04_abca1_ep300_recruitment"),
    AcetylatedOutput(bound=acetylated, pol=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, rna=gene.message).named("l04_abca1_ep300_output"),
)
start: dict[Stock, Quantity] = {acetylated: 0 * U}
