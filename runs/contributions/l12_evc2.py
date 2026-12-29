"""PMC3494391 supports a mammalian phospho-Smoothened:Evc/Evc2
association. R-HSA-5633051 and R-HSA-5632679. Use the activated SMO
cohort already present in l12_gpr161. Compare escape and PKA capture
at equal initial SMO with and without EVC2. Add the occupied state
once to SMO, each EVC chain and each basal tether chain.

Assume spatial partition during residence in the EvC zone. A receptor
there cannot escape laterally, recruit mobile PKA or contribute to
shaft GPR161 retrieval until released. This is a localization hypothesis,
without a claim about overlapping epitopes or downstream GLI activity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l08_evc import cilium, positioned
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gpr161 import smo
from runs.nuclear_inventory import cell


class EvCZone(BAF45Binding):
    source = (
        "One activated SMO per tethered EVC:EVC2. Borrow l08_evc "
        "capture 1/(U T), assume 2 T receptor residence within "
        "4 T nominal zone residence. Release before untethering."
    )


bound = cell.stock(cilium, "efcab7_iqce_evc_evc2_smo", U)
parts: tuple[Component, ...] = (
    Access(pool=positioned).named("positioned_evc_access"),
    EvCZone(scaffold=positioned, partner=smo, assembled=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
