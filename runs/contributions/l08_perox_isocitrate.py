"""MAR00713. Couple the two IDH1 reactions through the proposed
isocitrate shuttle (PMC7829553, human peroxisomal transport review).
Use the GEM paired flux as an effective limit on net passages.
Neither obligatory antiport nor a particular human transporter is
established. No transport activity assigned to HIF1A. Include return
under opposing gradients to permit peroxisomal NADPH regeneration.

Compare PHYH and PECR with vs without cytosolic isocitrate when
peroxisomal IDH1 is active and local AKG is available. Each outward
C6 trades for an inward C5. Track each acid on both sides and
local NADP(H) sums independently. No NADPH crosses the membrane.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh1 import isocitrate, keto
from runs.contributions.l10_perox_idh1 import isocitrate as local, keto as akg


class PeroxisomalExchange(Component):
    source = (
        "Assume symmetric dilute coefficients at equal effective volumes. "
        "Borrow peroxisomal ester exchange 1/(U T) at unit counter-solute. "
        "Fixed membrane area and charge compensation implicit."
    )
    ic: Stock = reads_amount(U)
    ix: Stock = reads_amount(U)
    kc: Stock = reads_amount(U)
    kx: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    export = cycle(rate=exchange * ix * kc, per_cycle=[move(1, ix, ic), move(1, kc, kx)],
                   publish_extent=True)
    uptake = cycle(rate=exchange * ic * kx, per_cycle=[move(1, ic, ix), move(1, kx, kc)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    PeroxisomalExchange(ic=isocitrate, ix=local, kc=keto, kx=akg),
    Access(pool=local).named("peroxisomal_isocitrate_access"),
)
start: dict[Stock, Quantity] = {}
