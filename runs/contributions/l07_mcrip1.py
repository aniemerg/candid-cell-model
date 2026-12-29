"""Nuclear ERK2 redistributes CTBP1 between MCRIP1 and CDH1-bound ZEB1.

R-HSA-9765960 and PMID 25728771 support S21/T30 phosphorylation and
weaker association. Count phosphate number without specifying order.
Assume singly marked MCRIP1 still binds and the double mark precludes
rebinding during this pulse. Use the same nuclear ERK2 as DUSP5 and
rapid ATP exchange. No independent effect on transcription assigned.

Supply 0.5 U MCRIP1 and CTBP1 at fixed ZEB1. Compare equal ERK2 with
and without DUSP5. Follow CTBP1 retained at CDH1 and BRG1 competition.
Both complexes reserve one CTBP1 and one client. Complete conversion
spends two ATP and yields two ADP. Retain phosphates in products and
fragments. No phosphatase assigned to MCRIP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import protein_turnover as pt
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_ctbp import ctbp1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dusp1 import marked as erk
from runs.nuclear_inventory import cell, nucleus


class McripContact(NucleosomeContact):
    source = "PMID 25728771. Borrow CTBP1 exchange 1/(U T) and 2 T residence."


class McripMark(CadherinTailTransfer):
    source = "Assume 1/T at unit ERK2 and saturating ATP with 1 U midpoint as for CDH1."


class McripRelease(Component):
    source = "PMID 25728771. Assume same transfer kinetics on bound and free client."
    kinase: Stock = reads_amount(U)
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * kinase * before * atp / (1 * U + atp),
                    per_cycle=[move(1, before, after), move(1, atp, adp), form(1, factor)],
                    publish_extent=True)


plain, single, double, bound, primed = (
    cell.stock(nucleus, "mcrip1_" + key, U)
    for key in ("free", "1p", "2p", "ctbp1", "1p_ctbp1")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, single, double, bound, primed)}
parts: tuple[Component, ...] = (
    *(McripContact(reader=ctbp1, free=x, bound=y).named(f"mcrip_contact_{i}")
      for i, (x, y) in enumerate(((plain, bound), (single, primed)))),
    *(McripMark(kinase=erk, before=x, after=y, atp=atp_c, adp=adp_c).named(f"mcrip_mark_{i}")
      for i, (x, y) in enumerate(((plain, single), (single, double), (bound, primed)))),
    McripRelease(kinase=erk, before=primed, after=double, factor=ctbp1, atp=atp_c, adp=adp_c),
    *(RemodelerAccess(pool=s).named(f"mcrip_access_{i}")
      for i, s in enumerate((plain, single, bound, primed))),
    pt.synthesis(plain, 0 * U / T, source="Optional nuclear MCRIP1 input."),
    *(pt.degradation(s, 0.1 / T, source="Borrow free CTBP1 lifetime of 10 T.")
      for s in (plain, single, double)),
)
