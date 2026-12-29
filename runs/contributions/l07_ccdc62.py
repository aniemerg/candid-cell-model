"""Recruit CCDC62 with estradiol-loaded ESR2 at the cyclin D1 locus.

Q6P9F0 PMID 19126643 reports ERbeta interaction, hormone-dependent
CCND1 promoter recruitment and enhanced expression in human cells.
For a permissive prostate epithelial context select the existing
unmodified FOS-JUN footprint. CTNNB1 and H3 acetylation are its
model prerequisites, not inferred requirements for CCDC62 binding.
Use a dwell-time mechanism for coactivation. The recruited footprint
remains productive but must release the receptor pair before losing
AP-1. No change in per-site transcription rate or locus weight.

Vary nuclear CCDC62 at fixed ESR2 and estradiol. Follow AP-1 residence,
CCND1 export and new cyclin available for CDK4. Both new states hold
one CCDC62, two ESR2 and two ligands. Only the promoter state holds
an acetylated site, CTNNB1 and FOS-JUN. The original promoter output
does not see that site again until release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_fos_sumo as f
from runs.contributions.l02_esr2_chaperone import esr2
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ErapContact(BAF45Binding):
    source = "Assume 1/(U T) encounter and 2 T residence for both steps as for FOS-JUN."


free, pair, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_ccdc62", "esr2_e2_ccdc62", "ccnd1_ap1_esr2_ccdc62",
))
parts: tuple[Component, ...] = (
    ErapContact(scaffold=esr2, partner=free, assembled=pair).named("esr2_add_ccdc62"),
    ErapContact(scaffold=f.normal, partner=pair, assembled=held).named("ccnd1_add_ccdc62"),
    RemodelerAccess(pool=pair).named("esr2_ccdc62_access"),
    RemodelerAccess(pool=f.normal).named("ccnd1_plain_ap1_access"),
    f.FosCompletion(productive=ac.productive, actb=f.tx.actb_available, aldh2=f.tx.aldh2_available,
                    available=held, message=f.cc.incoming).named("ccnd1_ccdc62_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
