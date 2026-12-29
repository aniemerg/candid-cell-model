"""R-HSA-9932450. Route the shared SMARCC1 homodimer–SMARCD1 trimer.

PMID 30343899 motivates modular BAF assembly. Use the existing trimer
formed in l07_ncbaf. SMARCE1 capture competes with BICRA, then SMARCB1
commits the same scaffold to the ARID route. Borrow order and stable
final capture from the SMARCC1-SMARCC2 model. Each intermediate holds
two SMARCC1 and one SMARCD1. Only committed scaffolds include SMARCB1.

Compare increasing BICRA at fixed SMARCE1 and limiting SMARCD1 for
canonical DPF2 capture and GBAF opening. Begin without prebuilt scaffold
to isolate the new route. The shared chain owner supplies and removes
free chains. No second SMARCD1 binding flux.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cbaf_arid import scaffold
from runs.contributions.l07_ncbaf import trimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smarcc import CoreStep, CoreCommitment, e1, b1
from runs.nuclear_inventory import cell, nucleus


tetramer = cell.stock(nucleus, "smarcc1_homodimer_smarcd1_smarce1", U)
parts: tuple[Component, ...] = (
    CoreStep(scaffold=trimer, partner=e1, assembled=tetramer).named("cbaf_smarce1"),
    RemodelerAccess(pool=tetramer).named("cbaf_tetramer_access"),
    CoreCommitment(partial=tetramer, final=b1, complete=scaffold).named("cbaf_smarcb1"),
)
start: dict[Stock, Quantity] = {tetramer: 0 * U}
