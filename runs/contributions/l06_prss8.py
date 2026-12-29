"""Q16651. At matched surface ENaC vary active prostasin and compare
sodium entry and the load on the Na/K pump. Prostasin makes the
second cut in the ENaC gamma subunit, after the furin cut, and frees
the inhibitory tract between them. The substrate that sets activity
is the assembled surface channel. The consumer of the modified state
is sodium entry, and through it the pump. Each cut moves one channel
to the opened stock and releases one tract. Prostasin is retained.
Epithelial context, conditional on the prostasin supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_enac import active as channel, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GammaTractRelease(Component):
    source = (
        "Bruns 2007 J Biol Chem 282:6153 (oocytes and cultured "
        "epithelial cells, as recalled, not re-read here) furin and "
        "prostasin cut the gamma subunit on either side of an "
        "inhibitory tract, and its release fully activates the "
        "channel. UniProt Q16651, trypsin-like preference for "
        "polybasic sites. No rate is taken from these. Assumed: the "
        "assembled surface channel already carries the furin cut, "
        "one prostasin cut per channel at a dilute 1/(U T) scale, "
        "and no inhibitor. Zymogen activation, GPI anchoring and "
        "serpin or Kunitz inhibition are absorbed in the active "
        "prostasin supply."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    tract: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * enzyme * substrate,
                per_cycle=[move(1, substrate, opened), form(1, tract)], publish_extent=True)


class OpenedChannel(Component):
    source = (
        "Vallet 1997 Nature 389:607 (oocytes) coexpressed "
        "channel-activating protease raised amiloride-sensitive "
        "current two to three fold. Borrowed as a 2.5-fold "
        "permeability of the opened channel over the 0.1/(U T) of "
        "l05_enac, which reads a whole-cell current ratio as a "
        "per-channel one. Sodium self-inhibition is kept as measured "
        "for the uncut channel in l05_enac (PMC2613628). Cleavage is "
        "reported to weaken it, which is not resolved here."
    )
    channel: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(0.25 / (U * T), nonnegative=True)
    _half = (44.9 / 45) * U
    _gate = (_half + 0.43 * outside) / (_half + outside)
    _rate = permeability * channel * _gate
    entry = flow(source=outside, target=inside, rate=_rate * outside, publish_total=True)
    exit_na = flow(source=inside, target=outside, rate=_rate * inside, publish_total=True)


# Owned here: active prostasin, the opened channel and the freed tract.
# The assembled channel and both sodium pools keep their owners and
# policies (channel_access in l11_sgk3). The opened channel is outside
# the SGK3 and NEDD4L route, an assumed limit, and leaves by turnover.
prostasin = cell.stock(cytosol, "surface_active_prostasin", U)
opened = cell.stock(cytosol, "surface_enac_abg_gamma_tract_released", U)
tract = cell.stock(cytosol, "outside_enac_gamma_inhibitory_tract", U)
parts: tuple[Component, ...] = (
    GammaTractRelease(enzyme=prostasin, substrate=channel, opened=opened,
                      tract=tract).named("l06_prss8_gamma_tract_release"),
    OpenedChannel(channel=opened, inside=sodium_in, outside=sodium_out).named("l06_prss8_opened_enac_entry"),
    synthesis(prostasin, 0 * U / T, source="Optional active prostasin supply. No Translation makes it yet."),
    degradation(prostasin, 0.1 / T, source="Assume 10 T active surface lifetime."),
    degradation(opened, 0.1 / T, source="Borrow the l05_enac 10 T channel residence."),
)
start: dict[Stock, Quantity] = {prostasin: 0 * U, opened: 0 * U, tract: 0 * U}
