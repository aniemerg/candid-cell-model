"""Insulin-dependent AKT can divert GATA2 before nuclear entry.

PMID 15837948 supports S401 phosphorylation and impaired nuclear
arrival in preadipocytes. Insulin acts upstream through the existing
INSR, IRS1 and PI3K route. Select its AKT2 as representative of Akt,
without isoform specificity. Use a limiting short pulse in which
marked chains remain cytosolic until loss. No Notch effect inferred.

PMID 15632071 supports nuclear GATA2 association with C/EBPα.
Resolve one p42 equivalent per GATA2. Assume the occupied fraction
is unavailable for TRIB2 and free p42 loss. This competition requires
coexpression and is a hypothesis about access, without assigning
direct regulation of TRIB2. Keep p30 separate.

At equal optional GATA2 and p42 input compare low versus high
active AKT2. Follow nuclear capture and p42 turnover, with one
GATA2 in each state and one p42 in the joint state. Every S401
event consumes ATP and retains phosphate through loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_cebpa import p42
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Gata2Mark(CadherinTailTransfer):
    source = "PMID 15837948. Assume 1/(U T) AKT2 transfer and 1 U ATP midpoint."


class Gata2Import(Component):
    source = "Assume 1 T mean nuclear delivery, transport machinery buffered."
    incoming: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    enter = flow(source=incoming, target=nuclear, rate=k * incoming)


plain = cell.stock(cytosol, "gata2_before_import", U)
marked = cell.stock(cytosol, "gata2_ps401", U)
factor = cell.stock(nucleus, "available_gata2", U)
bound = cell.stock(nucleus, "gata2_cebpa_p42", U)
parts: tuple[Component, ...] = (
    synthesis(plain, 0 * U / T, source="Optional preadipocyte GATA2 pulse."),
    *(degradation(s, 0.1 / T, source="Borrow p42 10 T lifetime.") for s in (plain, marked, factor)),
    RemodelerAccess(pool=plain).named("gata2_cyt_access"),
    RemodelerAccess(pool=factor).named("gata2_nuclear_access"),
    Gata2Mark(kinase=akt2, before=plain, after=marked, atp=atp_c, adp=adp_c),
    Gata2Import(incoming=plain, nuclear=factor),
    NucleosomeContact(reader=factor, free=p42, bound=bound).named("gata2_p42"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, marked, factor, bound)}
