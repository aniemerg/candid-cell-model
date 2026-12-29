"""Q8IZQ8. PMIDs 12640126 and 12663482 support SRF cooperation
and CArG-dependent smooth muscle alpha-actin transcription in smooth
muscle models. Transfer direction to the existing human ACTA2
promoter cohort. Assume one coactivator equivalent per SRF site and
mutual exclusion with MKL1. Do not convert reporter fold changes to
Pol II rates or add promoter weight.

At fixed 0.001 U promoter weight and limiting active MKL1 vary
nuclear MYOCD. Compare ACTA2 translation and cofilin occupancy.
Sum vacant and both cofactor-bound forms for promoter balance.
MYOCD stays with the promoter during transcription until release.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_mkl1 import Acta2Output, SrfContact, site, message
from runs.nuclear_inventory import cell, nucleus


class SrfAccess(Component):
    source = "Allow two unit-input cofactor capture hazards per T at full accessibility."
    vacant: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(vacant, capacity=limit * vacant, grant=proportional)


class MyocardinContact(SrfContact):
    source = "Borrow MKL1 capture at 1/T with unit cofactor and 2 T mean residence."


free = cell.stock(nucleus, "free_myocd", U)
bound = cell.stock(nucleus, "acta2_srf_myocd", U)
parts: tuple[Component, ...] = (
    SrfAccess(vacant=site),
    MyocardinContact(free=free, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    Acta2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("myocd_acta2"),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
