"""Vinexin alpha retention of an existing PXN–VCL–actin tether.

O60504. PMID 9885244 identifies vinculin proline-rich region binding
by two vinexin SH3 domains. PMID 30578314 supports the open vinculin
state on rigid ECM. In this permissive matrix context assume that
vinexin can bind while LD2 and actin occupy the vinculin tail.
Compare cadherin-associated vinculin and remaining polymer with varied
alpha isoform input. Count retained once each for vinexin, PXN, VCL
and filament ACTB. Do not create filament or infer stress-fiber force.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pxn_vcl import tether
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VinexinCapture(Component):
    source = (
        "Assume bivalent engagement by one alpha isoform and release "
        "before actin detachment. Match tether encounter at 1 U and "
        "2 T residence. Borrow 2/T competition with actin release."
    )
    adapter: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    stabilize = cycle(rate=bind * adapter * tether,
                      per_cycle=[move(1, tether, retained), spend(1, adapter)])
    release = cycle(rate=off * retained,
                    per_cycle=[move(1, retained, tether), form(1, adapter)])


adapter = cell.stock(cytosol, "vinexin_alpha", U)
retained = cell.stock(cytosol, "sorbs3_alpha_pxn_vcl_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=tether).named("pxn_vcl_actb_access"),
    # l02_srcin1_sorbs3 also draws on free vinexin alpha.
    Access(pool=adapter).named("vinexin_alpha_access"),
    VinexinCapture(adapter=adapter, tether=tether, retained=retained),
)
# PMID 35579278 liver estimate of 34300 copies/cell does not resolve alpha or local U.
start: dict[Stock, Quantity] = {adapter: 0 * U, retained: 0 * U}
