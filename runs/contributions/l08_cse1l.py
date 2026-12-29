"""Ran-dependent return of the two shared nuclear import adapters.

P55060, PMID 9323134. Model a 1:1:1 CAS:Ran-GTP:importin-alpha
complex and export only after cargo release. Assume equal accessibility
of the two isoforms. At fixed KPNB1, nuclear Ran and KPNA1 cargo, vary
nuclear KPNA6 and follow renewed KPNA1 import. Count the two occupied
states separately in adapter balances and together with free CAS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_xpot as x, l08_kpna1 as one, l08_kpna6 as six
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class CasReturn(Component):
    source = (
        "Borrow XPOT 1 T loading and RanGAP release times at unit "
        "inputs. Pool pore transit, RanBP1-assisted hydrolysis and "
        "rapid CAS reentry. Buffer water and protons. Stable receptors."
    )
    receptor: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=loading * adapter * receptor * gtp,
                 per_cycle=[spend(1, adapter), spend(1, gtp), move(1, receptor, bound)])
    unload = cycle(rate=release * gap * bound,
                   per_cycle=[move(1, bound, receptor), form(1, mobile), form(1, gdp), form(1, pi)],
                   publish_extent=True)


class CasCapacity(Component):
    source = "Allow two unit adapter requests before sharing equally weighted capacity."
    receptor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    allocation = share(receptor, capacity=limit * receptor, grant=proportional)


cas = cell.stock(nucleus, "free_cse1l", U)
first = cell.stock(nucleus, "cas_ran_gtp_kpna1", U)
second = cell.stock(nucleus, "cas_ran_gtp_kpna6", U)
common = dict(receptor=cas, gtp=x.ran_gtp, gap=x.gap, gdp=x.ran_gdp, pi=phosphate_c)
parts: tuple[Component, ...] = (
    CasCapacity(receptor=cas),
    CasReturn(adapter=one.nuclear, mobile=one.alpha, bound=first, **common).named("cas_kpna1"),
    CasReturn(adapter=six.inside, mobile=six.adapter, bound=second, **common).named("cas_kpna6"),
)
start: dict[Stock, Quantity] = {cas: 0 * U, first: 0 * U, second: 0 * U}
