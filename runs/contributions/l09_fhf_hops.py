"""FHF-delivered cargo reaches the lysosome through a HOPS tether.

Q8N612 with the FHF complex, PMID 18799622 (Xu et al. 2008, Mol Biol Cell):
the FTS/Hook/FHIP complex associates with components of the homotypic fusion
and vacuole protein sorting complex, depleting FTS impairs trafficking of
epidermal growth factor from early to late endosomes and lysosomes and the
clustering of LAMP1-positive compartments that VPS18 overexpression drives,
so the complex promotes vesicle trafficking or fusion through HOPS. The GO
rows give lysosome organization and FHF complex membership from that study.

l11_fhf carries cargo on the FHF adaptor with dynein and dynactin and leaves
it in a delivered pool with no further fate, while l09_vps33a completes a
HOPS tether on the HOOK1 site of l01_hook1 and fuses STX7-docked cargo with
the lysosome. Join them: a completed tether takes the FHF-delivered cargo,
can let it go again, and fusion spends one fusion-ready lysosome capacity
unit of l09_reformation and returns the tether.

So the delivered cargo has a destination, and the two cargo classes compete
for the tethers that HOOK1 sites supply and for lysosome capacity, which
autophagic delivery and the ADRB2 route also draw on. The FHF cargo pulse is
absent by default.

The trans-SNARE set for this vesicle is not resolved: l09_stx7 builds one
only for its own cargo, so no SNARE is spent or formed here, which leaves
the fusion incompletely accounted rather than claiming a SNARE-free event.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_hook1 import site
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fhf import arrived
from runs.nuclear_inventory import cell


class TetheredDelivery(Component):
    source = (
        "PMID 18799622 for the HOPS association and the trafficking "
        "requirement, with no rate, stoichiometry or order. Borrow the "
        "l09_vps33a values: 1/(U T) recruitment of cargo by a completed "
        "tether, 2 T abortive residence and 2/(U T) completion at unit "
        "free capacity. One tether per vesicle, released on fusion. The "
        "paper's VPS18 clustering is not separated from fusion here."
    )
    tether: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    used: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(2 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * tether * cargo,
                    per_cycle=[move(1, cargo, held), spend(1, tether)], publish_extent=True)
    detach = cycle(rate=off * held, per_cycle=[move(1, held, cargo), form(1, tether)])
    fuse = cycle(rate=fusion * held * slot,
                 per_cycle=[spend(1, held), move(1, slot, used), form(1, tether), form(1, lumen)],
                 publish_extent=True)


held = cell.stock(lysosome, "hops_fhf_delivered_cargo", U)
lumen = cell.stock(lysosome, "lysosomal_fhf_cargo", U)
# The tether sites, the FHF cargo and the lysosome capacity keep their
# declarations, starting amounts and policies with their owners.
parts: tuple[Component, ...] = (
    TetheredDelivery(tether=site, cargo=arrived, held=held, slot=ready, used=spent,
                     lumen=lumen).named("l09_fhf_hops_delivery"),
    Access(pool=arrived).named("l09_fhf_delivered_cargo_access"),
    Access(pool=held).named("l09_hops_fhf_cargo_access"),
)
# Each held unit counts one FHF cargo and one HOPS tether, and each fused
# unit one cargo inside the lysosome with one capacity unit spent.
start: dict[Stock, Quantity] = {held: 0 * U, lumen: 0 * U}
