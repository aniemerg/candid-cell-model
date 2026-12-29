"""Reversible CBCA loading supplies the existing ZC3H18:NEXT route.

R-HSA-9930056. In human cells CBC partners can exchange dynamically
(PMC5368414). Treat dissociation of the bridge together with NEXT
before exosome docking as an effective reversible step. Their exact
order is unresolved. Separate initial CBC binding and ARS2 recruitment
so neither partner is created by subsequent degradation of a pulse.

Supply naked capped short RNA here instead of preloaded l04_next.cargo.
At fixed Am input compare 0 and 0.5 U additional short RNA. Track
shared CBC and SRRT, Am capture, ZC3H18 residence and exosome loading.
Each short RNA occupies at most one CBC, and ARS2 only from CBCA
onwards. Return of both proteins on digestion belongs to l04_next.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_next as disposal, l09_srrt as cap
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ShortCapBinding(cap.CapResidence):
    source = "PMC3923317. Borrow SRRT 1/T capture and release at unit amounts for a PROMPT."


class TetherExchange(Component):
    source = (
        "PMC5368414. Use an assumed 1 T residence before dissociation "
        "in the absence of docking. Borrow SRRT 2/T access ceilings."
    )
    tethered: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    detach = cycle(
        rate=release * tethered,
        per_cycle=[spend(1, tethered), form(1, cargo), form(1, bridge), form(1, adaptor)],
        publish_extent=True,
    )


short = cell.stock(nucleus, "capped_prompt", U)
bound = cell.stock(nucleus, "cbc_prompt", U)
capture = ShortCapBinding(cap=short, cbc=cap.free, bound=bound, factor=cap.srrt, held=disposal.cargo)
exchange = TetherExchange(tethered=disposal.tethered, cargo=disposal.cargo,
                          bridge=disposal.bridge, adaptor=disposal.adaptor)
parts: tuple[Component, ...] = (
    capture, exchange,
    Access(pool=cap.free).named("free_cbc_access"),
    Access(pool=cap.srrt).named("free_srrt_access"),
    Access(pool=bound).named("cbc_prompt_access"),
    Access(pool=disposal.cargo).named("cbca_prompt_access"),
    Access(pool=disposal.tethered).named("next_prompt_access"),
)
start: dict[Stock, Quantity] = {short: 0 * U, bound: 0 * U}
