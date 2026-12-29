"""Hepatic PPARalpha allocation between ncBAF and the CPT1A PPRE.

J Lipid Res 2025, PII S0022227525001361, Fig 5, HepG2 association
and intron 1 ChIP data support reduced PPARalpha access with BRD9.
Represent one ncBAF-bound receptor as temporarily unavailable. Assume
this also occupies the remodeler and precedes PIAS4 access. No local
ATP-dependent remodeling step inferred. As at ACOX1 assume ligand and
RXR permissive. Start with muscle_fraction zero and the RORA component
of CPT1A off to isolate the PPRE portion of the response.

Use 0.001 U sites. Compare early CPT1A RNA, outer membrane CPT1 and
acylcarnitine formation at matched PPARalpha with and without ncBAF
capture. Both occupied states hold one untagged receptor. Only the
soluble contact holds BRD9. Reuse existing translation and turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_cpt1a import message
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import gbaf
from runs.contributions.l10_ppara import receptor
from runs.nuclear_inventory import cell, nucleus


class IntronicCapture(PromoterBinding):
    source = "Use accessible PPRE capture at 1/(U T) and 2 T residence as for ACOX1."


class Brd9Contact(BAF45Binding):
    source = "Assume the same 1/(U T) and 0.5/T as the PPRE for lack of relative affinity data."


class IntronicResponse(MNTTemplate):
    source = "Use the RORA completion scale per PPRE unit, including maturation and export."


site, bound, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "cpt1a_ppre", "cpt1a_ppara_rxr", "brd9_ncbaf_ppara",
))
parts: tuple[Component, ...] = (
    Brd9Contact(scaffold=gbaf, partner=receptor, assembled=held),
    IntronicCapture(free=receptor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    IntronicResponse(productive=ac.productive, actb=tx.actb_available,
                     aldh2=tx.aldh2_available, available=bound, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
