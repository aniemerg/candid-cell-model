"""MKL1 SUMO occupancy tunes a conditional SRF-driven ACTA2 cohort.

R-HSA-3900070, PMID 16098147. Count occupied K499, K576 and K624
sites without imposing an order. Assume equal independent transfers
and leave SUMO1 on the short nuclear pulse. Use reporter repression
as a limit where only untagged MKL1 forms productive SRF contacts.
PMIDs 16997888 and 27751947 motivate a conditional smooth muscle
transcriptional context. No actin-driven import or force inference.

Allocate 0.001 U SRF-equipped promoter weight from background Pol II.
At fixed nuclear MKL1 compare 0 and 0.5 U charged UBC9. Track ACTA2
RNA, loading into the shared cortical cycle and cofilin availability.
The sum of tagged forms weighted by occupancy equals discharged UBC9.
Each translated precursor takes one ATP on maturation, retained on
the monomer until the existing filament hydrolysis step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_acta2 import loaded
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MklTag(Component):
    source = "PMID 16098147. Assume DNMT1 1/(U T) UBC9 transfer per remaining site, E3 implicit."
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=3 * k * zero * donor, per_cycle=[move(1, zero, one), move(1, donor, spent)])
    second = cycle(rate=2 * k * one * donor, per_cycle=[move(1, one, two), move(1, donor, spent)])
    third = cycle(rate=k * two * donor, per_cycle=[move(1, two, three), move(1, donor, spent)])


class SrfContact(PromoterBinding):
    source = "PMID 16997888. Assume one cofactor per SRF dimer site and common 2 T residence."


class Acta2Output(MNTTemplate):
    source = "PMID 27751947. Assume one weight per competent site and rapid export."


class Acta2Maturation(Component):
    source = "Assume processing and folding rapid, 1 T loading at 1 U ATP, Mg buffered."
    precursor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=k * precursor * atp, per_cycle=[move(1, precursor, monomer), spend(1, atp)],
                 publish_extent=True)


mkl1, single, double, triple = (cell.stock(nucleus, f"mkl1_sumo1_count_{i}", U) for i in range(4))
site = cell.stock(nucleus, "acta2_srf_sites", U)
bound = cell.stock(nucleus, "acta2_srf_mkl1", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, f"acta2_{name}", U) for name in ("mrna", "inactive_mrna", "ribosomes", "apo")
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (mkl1, single, double, triple, site, bound, message, inactive, engaged, precursor)
}
parts: tuple[Component, ...] = (
    MklTag(zero=mkl1, one=single, two=double, three=triple, donor=charged, spent=free),
    RemodelerAccess(pool=mkl1).named("mkl1_access"),
    SrfContact(free=mkl1, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    Acta2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("acta2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_acta2"),
    Acta2Maturation(precursor=precursor, atp=atp_c, monomer=loaded),
)
