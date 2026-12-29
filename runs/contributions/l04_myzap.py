"""PMID 20093627. MYZAP associates with MRIP and promotes
Rho-dependent SRF reporter output inhibited by MRIP. Assume only
unoccupied junctional MYZAP supports the signal and engaged MRIP
is unavailable to myosin phosphatase. Select shared RhoA-GTP as a
permissive signal. Neither signal is a DNA-binding component.

Hypothesis for cardiac ACTC1: represent reporter activation as
effective recruitment of unmarked SRF with permissive coactivators.
Keep the independent DMPK increment. At equal incoming SRF, RhoA
and MYZAP vary MRIP. Follow MYPT1 localization and ACTC1 reaching
thin filaments. One dimer and promoter per active footprint. Count
each MYZAP:MRIP in both totals. No added promoter weight.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_srf_t159 as sr, transcription as tx
from runs.contributions.l01_nuak2 import mrip
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class JunctionalResponse(PromoterBinding):
    source = "Assume 1 U signal half-scales. Borrow ACTC1 docking and 2 T residence."
    adaptor: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    _gate = adaptor / (1 * U + adaptor) * rho / (1 * U + rho)
    bind = cycle(
        rate=PromoterBinding.association * PromoterBinding.free * _gate * ac.recruitable.of(
            PromoterBinding.vacant, PromoterBinding.opened, PromoterBinding.closed),
        per_cycle=[spend(1, PromoterBinding.free), spend(1, PromoterBinding.vacant),
                   form(1, PromoterBinding.bound)],
    )


free = cell.stock(cytosol, "junctional_myzap", U)
held = cell.stock(cytosol, "junctional_myzap_mrip", U)
bound = cell.stock(nucleus, "actc1_rho_responsive_srf", U)
parts: tuple[Component, ...] = (
    # Borrow MRIP unit encounter and 2 T dwell from NUAK2.
    CapPartner(cap=free, partner=mrip, occupied=held, association=1 / (U * T)).named("myzap_mrip"),
    Access(pool=sr.site).named("actc1_site_access"),
    JunctionalResponse(adaptor=free, rho=signal, free=sr.basal, vacant=sr.site,
                       bound=bound, opened=ac.opened, closed=ac.closed),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=sr.message).named("myzap_actc1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, held, bound)}
