"""Opposing ERK2 and mobile calcineurin inputs to ELK1 at FOS.

PMID 10329725 supports direct calcineurin removal of S383 and
reduced MAPK-dependent FOS induction. Select PPP3CB as catalytic
chain of the shared PPP3R1-CaM complex released from AKAP5.
Assume rapid nuclear access of the mobile fraction, with phosphate
exchange and buffered water. Family evidence does not establish
isoform specificity. Total liver PPP3CB cannot set this active pool.

PMID 7615093 supports ERK2-enhanced ELK1 recruitment to SRF.
Resolve one effective S383 phosphate and one ELK1 per SRF dimer.
Assume resident SRF and alternate productive promoter states.
Share initiation capacity with TOX3 without implying that ELK1
binds CREB motifs. Send both outputs to the same processing route.

At equal nuclear ERK2 compare absent and positive mobile calcineurin.
Follow FOS RNA, JUN capture and CCND1 output. TOX3 can offset the
loss of ELK1-dependent transcription. Count bound in ELK1 and FOS
locus totals. Each completed mark-reset pair costs one ATP and
returns ADP and phosphate. Ignore loss while bound.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac
from runs.contributions import l04_tox3 as f, transcription as tx
from runs.contributions.l02_akap5 import mobile, phosphate_c
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dusp1 import marked as erk2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Elk1Mark(CadherinTailTransfer):
    source = "PMID 7615093. Assume 1/(U T) transfer and 1 U ATP midpoint."


class Elk1Reset(Component):
    source = "PMID 10329725. Borrow effective NFAT reset rate at unit mobile enzyme."
    phosphatase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    strip = cycle(rate=k * phosphatase * substrate,
                  per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


plain = cell.stock(nucleus, "free_elk1", U)
marked = cell.stock(nucleus, "elk1_ps383", U)
bound = cell.stock(nucleus, "fos_srf_elk1_ps383", U)
parts: tuple[Component, ...] = (
    synthesis(plain, 0 * U / T, source="Optional MAPK-responsive ELK1 cohort."),
    *(degradation(s, 0.1 / T, source="Assume 10 T free nuclear lifetime.") for s in (plain, marked)),
    *(RemodelerAccess(pool=s).named("elk1_access_" + name) for s, name in
      ((plain, "plain"), (marked, "marked"), (f.vacant, "fos"))),
    Elk1Mark(kinase=erk2, before=plain, after=marked, atp=atp_c, adp=adp_c),
    Elk1Reset(phosphatase=mobile, substrate=marked, product=plain, pi=phosphate_c),
    PromoterBinding(free=marked, vacant=f.vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("fos_srf_capture"),
    f.FOSOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=f.rna).named("fos_from_elk1"),
)
start: dict[Stock, Quantity] = {plain: 0 * U, marked: 0 * U, bound: 0 * U}
