"""PAPD5-dependent H/ACA snoRNA maturation draws PARN from mRNA decay.

Q8NDF8 RHEA:11332. Human cells (PMID 22442037) accumulate oligoadenylated
H/ACA intermediates when PARN is limiting. Reuse nucleolar TENT4B
from spacer disposal. Choose two ATP per short tail as in l04_zcchc7.
Count one PARN per nuclear intermediate. Assume rapid partition of
available PARN between cytoplasm and nucleus, lumping import into
capture and return into trimming. The extent of exchange is unknown.
Only available PARN contributes to l04_pan2 and l04_ksrp.

Compare equal precursor cohorts at different PAPD5 abundance. Each
RNA is precursor, tailed, engaged or trimmed. Count two incorporated
AMP per tailed or engaged RNA and two returned per completed trimming.
Exclude any unmodeled terminal trimming of genome-encoded residues.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_ksrp import parn
from runs.contributions.l04_zcchc7 import papd5
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c
from runs.nuclear_inventory import cell, nucleus


class GuideMaturation(Component):
    source = (
        "PMID 22442037. Assume initiation-limited extension at 1/T "
        "with unit ATP and enzyme, 1 T capture at unit PARN and 1 T "
        "processing. Rapid nucleotide exchange. Water buffered."
    )
    writer: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    tail = cycle(rate=extension * writer * precursor * atp,
                 per_cycle=[move(1, precursor, tailed), spend(2, atp), form(2, ppi)], publish_extent=True)
    bind = cycle(rate=capture * nuclease * tailed, per_cycle=[spend(1, nuclease), move(1, tailed, engaged)])
    trim = cycle(rate=turnover * engaged,
                 per_cycle=[move(1, engaged, trimmed), form(1, nuclease), form(2, amp)], publish_extent=True)


precursor, tailed, engaged, trimmed = (
    cell.stock(nucleus, "haca_snorna_" + stage, U) for stage in ("precursor", "oligo_a", "parn", "trimmed")
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, tailed, engaged, trimmed)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=parn).named("parn_access"),
    GuideMaturation(writer=papd5, nuclease=parn, precursor=precursor, tailed=tailed,
                    engaged=engaged, trimmed=trimmed, atp=atp_c, ppi=ppi, amp=amp),
)
