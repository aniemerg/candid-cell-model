"""NFE2L2 access to NQO1 competes with cytosolic KEAP1.

R-HSA-9759141. PMID 19273602 supports EP300-dependent acetylation
and promoter binding. PMID 16314513 supports CHD6 association and
NQO1 expression. Model the acetylation-sensitive increment only.
Use one representative lysine transfer on nuclear entry, one MAFK
and one CHD6 per occupied element. Assume rapid entry and negligible
reverse export in this pulse. No CHD6 ATPase turnover inferred.

Allocate 0.001 U competent promoter weight from background Pol II.
At equal soluble NFE2L2 and MAFK vary CHD6 from 0 to 0.5 U. Follow
KEAP1 capture, NQO1 RNA, NADH usage and quinol release. Keep a single
NQO1 supply and loss owner. Each induced active site assumes one
translated chain and buffered FAD and dimer assembly. Count the pair,
occupied and induced states toward NFE2L2 and MAFK, the latter two
toward promoter, and only induced toward CHD6.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr, l10_nqo1 as n
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k18 import K18Writing, donor, coa
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_keap1 import factor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NrfEntry(K18Writing):
    source = "PMID 19273602. Borrow 0.3/(U² T) K18 transfer for rapid import and acetylation."


class NqoContact(NucleosomeContact):
    source = "R-HSA-9759141. Assume 1/(U T) association and 2 T residence per partner."


class NqoSite(PromoterBinding):
    source = "R-HSA-9759141. Borrow common open fraction and promoter exchange scale."


class NqoOutput(MNTTemplate):
    source = "PMID 16314513. One weight per occupied site, rapid processing and export."


class NqoSupply(Component):
    source = "Borrow NAMPT fractional induction law. Assume maximum doubling at high message and 0.001 U midpoint."
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    induce = control(target=supply, replace=supply.baseline * (1 + message / (0.001 * U + message)))


acetyl, mafk, pair, site, occupied, chd6, induced = (
    cell.stock(nucleus, key, U) for key in (
        "acetyl_nfe2l2", "free_mafk", "acetyl_nfe2l2_mafk", "nqo1_site",
        "nqo1_nfe2l2_mafk", "free_chd6", "nqo1_nfe2l2_mafk_chd6",
    )
)
message = cell.stock(cytosol, "nqo1_inducible_mrna", U)
inactive = cell.stock(cytosol, "nqo1_inactive_mrna", U)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (acetyl, mafk, pair, site, occupied, chd6, induced, message, inactive)
}
supply, = (p for p in n.parts if isinstance(p, pt.Synthesis) and p.protein.key == n.active.key)
parts: tuple[Component, ...] = (
    NrfEntry(enzyme=p300, acceptor=factor, marked=acetyl, donor=donor, coa=coa),
    NqoContact(reader=mafk, free=acetyl, bound=pair).named("nqo1_pair"),
    NqoSite(free=pair, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    NqoContact(reader=chd6, free=occupied, bound=induced).named("nqo1_chd6_contact"),
    NqoOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=induced, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("nqo1_decay"),
    NqoSupply(supply=supply.produce, message=message),
    # nqo1_site is spent by the MAFK branch here and by the MAFG branch in
    # l07_mafg, and free_mafk now also by the competing BACH1 pairing in
    # l06b_bach1_are. Both pools this module owns therefore need a finite
    # shared allocation. Appended, so existing instance names keep their
    # indices.
    *(RemodelerAccess(pool=s).named(f"nqo1_access_{i}")
      for i, s in enumerate((pair, occupied, chd6, site, mafk))),
    pt.synthesis(chd6, 0 * U / T, source="Optional nuclear CHD6 pulse."),
    pt.degradation(chd6, 0.1 / T, source="Borrow CHD8 10 T free lifetime and bound protection."),
)
