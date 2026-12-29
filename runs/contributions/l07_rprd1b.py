"""RPRD1B-dependent CCND1 transcript delivery to the eIF4E route.

PMID 22264791, human cell and in vitro transcription assays, supports
promoter occupancy and Pol II association at CCND1. Extrapolate only
the transcriptional contact to a conditional cycling cell. Assume one
RPRD1B homodimer (doi:10.1038/nsmb.2853) per TAF1-marked footprint.
Fold loop formation, CTD state and successful termination into an
effective completion weight. Reuse productive Pol II and its existing
recycling. No additional polymerase return or phosphatase reaction.

At fixed TAF1 and weak competing SP1 compare nuclear CCND1 delivery
and eIF4E export across free reader inputs. The footprint keeps its
acetyl mark and two reader chains until release. Omit replacement
during the pulse. Q9NQG5 hepatocyte total copies (PMID 35579278)
do not resolve active nuclear dimers or the cycling cell volume.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_hhex import incoming
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_taf1 import marked
from runs.nuclear_inventory import cell, nucleus


class RprdPair(GmncDimer):
    source = "Assume 1/(U T) pairing and 2 T residence as for CCND1 p52 dimers."


class RprdFootprint(BAF45Binding):
    source = "Assume exclusive capture on the SP1 binding and release scales of 1/(U T) and 0.5/T."


class CyclinCompletion(MNTTemplate):
    source = "Use one BCL3-equivalent CCND1 completion weight per occupied site."


chain, pair, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_rprd1b", "rprd1b_homodimer", "ccnd1_h3ac_rprd1b",
))
parts: tuple[Component, ...] = (
    RprdPair(chain=chain, pair=pair),
    RprdFootprint(scaffold=marked, partner=pair, assembled=held),
    RemodelerAccess(pool=pair).named("rprd1b_pair_access"),
    CyclinCompletion(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=held, message=incoming),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
