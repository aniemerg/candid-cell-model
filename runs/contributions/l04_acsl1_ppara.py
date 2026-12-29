"""R-HSA-1989778 and PMID 19710929. Select MED1-dependent
coactivation in a permissive hepatic context. Borrow ligand and
RXR availability from l07_smarcd1_acox1 and the existing MED1
core assignment from l04_thrb_med1. Contact represents coactivation
before PIC exchange. Do not create extra polymerase. Allocate up
to 0.001 U from background Pol II and include export in RNA output.

Compare equal PPARA across site pulses for CPT1A competition,
free Mediator, and fatty acid trapping on the cytosolic face.
Count one receptor per occupied site and one core only in held.
Augment the existing ACSL1 supply rather than adding another
turnover process. Do not infer active cofactor stoichiometry from
total hepatocyte protein copies.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l05_pnpla2 as lipid, transcription as tx, translation as tr
from runs.contributions.l04_mediator_pic import med
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_chd6 import NqoSupply
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class AcslResponse(NqoSupply):
    source = "Borrow the NQO1 0.001 U half-response and doubling limit for effective translation."


site, bound, held = nuclear = tuple(cell.stock(nucleus, k, U) for k in (
    "acsl1_ppre", "acsl1_ppara_rxr", "acsl1_ppara_rxr_med1",
))
message = cell.stock(cytosol, "acsl1_induced_mrna", U)
inactive = cell.stock(cytosol, "acsl1_inactive_mrna", U)
supply, = (p for p in lipid.parts if isinstance(p, pt.Synthesis) and p.protein.key == lipid.ligase.key)
parts: tuple[Component, ...] = (
    # Match PPRE and Mediator unit encounters of 1 T and 2 T residence.
    PromoterBinding(free=receptor, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("acsl1_site"),
    Access(pool=bound).named("acsl1_site_access"),
    CtBPContact(reader=med.core, free=bound, bound=held).named("acsl1_med1"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=held, message=message).named("acsl1_mrna"),
    tr.MessageDecay(message=message, inactive=inactive).named("acsl1_decay"),
    AcslResponse(supply=supply.produce, message=message),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, message, inactive)}
