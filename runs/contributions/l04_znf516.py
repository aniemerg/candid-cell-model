"""PMID 25578880. Mouse brown adipocyte studies support proximal
Ucp1 promoter binding by Zfp516 and association with PRDM16.
Select a coactivation-dependent fraction in an optional human
brown adipocyte context. Use a supplied nuclear PRDM16 cohort,
distinct from pre-import histone writer in l07_prdm16. No claim
that all ZNF516 activity requires PRDM16.

Reassign up to 0.001 U of the original 0.01 U enhancer allocation
to these receptive promoters. Separate cohorts avoid assuming
competition between different DNA elements. Vary ZNF516 at fixed
nuclear PRDM16 to compare message supply and proton equivalents
available to ATP synthase. Count one of each factor in free pair
and engaged site. Retain existing UCP1 turnover and ATP inhibition.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_ebf2 as u, transcription as tx
from runs.contributions.l07_ctbp import CtBPContact
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ProximalUcp1(u.Ebf2Occupancy):
    source = "Borrow EBF2 recruitment 1/(U T) and 0.5/T release."


free, partner, pair, site, bound = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_znf516", "nuclear_prdm16", "znf516_prdm16", "ucp1_proximal_site", "ucp1_znf516_prdm16",
))
parts: tuple[Component, ...] = (
    # Assume the same 1 T unit encounter and 2 T residence for partner exchange.
    CtBPContact(reader=free, free=partner, bound=pair).named("znf516_prdm16_contact"),
    Access(pool=pair).named("znf516_prdm16_access"),
    ProximalUcp1(factor=pair, site=site, occupied=bound),
    u.mnt.MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                      available=bound, message=u.message).named("znf516_ucp1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
