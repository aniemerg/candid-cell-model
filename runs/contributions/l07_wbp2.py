"""Q969T9. PMID 16772533 reports progesterone receptor coactivation
by WBP2 and WBP2 dependence of YAP coactivation. Use only existing
ligand-bound untagged PR-B sites. Assume WBP2 capture before nuclear
YAP, and eligibility of the PDLIM7-delivered phosphotyrosine pool.
Neither a requirement for this mark nor direct promoter binding by
WBP2 is inferred.

At matched PR-B and imported YAP compare nuclear WBP2 pulses.
Follow reporter RNA and remaining YAP for TEAD1. Each occupied
state retains one PR-B tracer, hormone and WBP2. The final state
also holds one marked YAP. Assume PIAS3 access resumes only upon
release. Keep the closed WBP2 pulse and use at most 0.0005 U sites
to reserve up to 0.001 U of residual Pol II weight.
"""
from cellmodel import Component, Quantity, Stock, U, external, flow, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l10_pgr as pr, transcription as tx
from runs.contributions.l01_pdlim7 import inside
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class WbpContact(NucleosomeContact):
    source = "Match receptor 1/(U T) capture and 2 T residence for both partners."


class Coactivation(Component):
    source = "Illustrative 1.5-fold WBP2 and twofold joint reporter activity relative to occupied PR-B."
    single: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    first = parameter(1.5, nonnegative=True)
    both = parameter(2, nonnegative=True)
    produce = flow(source=external("implicit_nucleotides"), target=rna,
                   rate=ac.elongation.turnover * productive * (first * single + both * joint)
                   / (actb + aldh2 + 1 * U), publish_total=True)


factor, single, joint = (
    cell.stock(nucleus, key, U) for key in ("nuclear_wbp2", "prb_wbp2", "prb_wbp2_py_yap1")
)
parts: tuple[Component, ...] = (
    WbpContact(reader=factor, free=pr.occupied, bound=single).named("wbp2_prb"),
    WbpContact(reader=inside, free=single, bound=joint).named("wbp2_py_yap"),
    RemodelerAccess(pool=inside).named("imported_py_yap_access"),
    RemodelerAccess(pool=single).named("wbp2_prb_access"),
    Coactivation(single=single, joint=joint, productive=ac.productive, actb=tx.actb_available,
                 aldh2=tx.aldh2_available, rna=pr.rna).named("wbp2_coactivation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, single, joint)}
