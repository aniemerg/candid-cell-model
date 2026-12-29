"""Optional motile cilium. Vary axonemal CFAP45 at fixed AK8 and
follow free AMP and its effect on AMPK. Count occupied AMP once in
total adenylates and once in the phosphate sum. Count both anchored
states toward AK8 and CFAP45 totals. No catalytic gain inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_ak8 import active, AdenylateBuffer
from runs.nuclear_inventory import cell


class AxonemalRetention(Component):
    source = (
        "Q9UL16, PMID 33139725, CFAP45 AMP affinity and association "
        "with AK8. Assume one exposed accessory AMP site per anchored "
        "pair, distinct from catalytic occupancy. Assume freely exchanging "
        "adenylates as for l12_spokes and unaltered l12_ak8 kinetics. "
        "Use 1 T encounters at unit partners and 2 T dwell as a sensitivity "
        "case. No binding constant inferred from AK8 substrate Km."
    )
    free: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    partition = share(pair, capacity=ceiling * pair, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * free * anchor,
                    per_cycle=[move(1, free, pair), spend(1, anchor)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, free), form(1, anchor)])
    bind = cycle(rate=binding * pair * ligand,
                 per_cycle=[move(1, pair, loaded), spend(1, ligand)], publish_extent=True)
    leave = cycle(rate=off * loaded, per_cycle=[move(1, loaded, pair), form(1, ligand)])


anchor = cell.stock(cilium, "accessible_cfap45", U)
pair = cell.stock(cilium, "cfap45_ak8", U)
loaded = cell.stock(cilium, "cfap45_ak8_bound_amp", U)
parts: tuple[Component, ...] = (
    AxonemalRetention(free=active, anchor=anchor, pair=pair, ligand=amp, loaded=loaded),
    AdenylateBuffer(enzyme=pair, mono=amp, di=adp_c, tri=atp_c).named("cfap45_ak8_empty"),
    AdenylateBuffer(enzyme=loaded, mono=amp, di=adp_c, tri=atp_c).named("cfap45_ak8_occupied"),
)
start: dict[Stock, Quantity] = {anchor: 0 * U, pair: 0 * U, loaded: 0 * U}
