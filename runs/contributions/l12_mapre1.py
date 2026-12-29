"""Q15691. PMID 23926272 reports ordered recruitment of dynactin
at axonal tips in mouse neurons. Resolve an optional EB1 route with
CLIP-170. Represent growing ends by accessible polymer at fixed mean
length as in l01_kif2a. Assume handoff to the existing BICD2 complex
as a representative initiating assembly. The neuronal study does
not assign a particular cargo or adaptor to all such encounters.

Compare BICD2 delivery and free dynactin at fixed CLIP-170 with and
without EB1. Count each tip pair and loaded tip toward both dimer
totals. Loaded also carries one dynactin until release or handoff.
No polymer consumption, stepping or duplicate delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynein, dynactin, bicd2, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TipCapture(Component):
    source = __doc__
    eb1: Stock = reads_amount(U)
    clip: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    # Assume 1 T capture at unit partners and abundant lattice.
    # Borrow l11_dynactin residence and tripartite assembly scales.
    limit = parameter(2 / T, nonnegative=True)
    pairs = share(pair, capacity=limit * pair, grant=proportional)
    exits = share(loaded, capacity=limit * loaded, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = parameter(0.5 / (U * U * T), nonnegative=True)
    localize = cycle(rate=capture * eb1 * clip * lattice / (1 * U + lattice),
                     per_cycle=[move(1, eb1, pair), spend(1, clip)])
    depart = cycle(rate=release * pair, per_cycle=[move(1, pair, eb1), form(1, clip)])
    recruit = cycle(rate=capture * pair * scaffold,
                    per_cycle=[move(1, pair, loaded), spend(1, scaffold)])
    escape = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, pair), form(1, scaffold)])
    handoff = cycle(rate=assemble * loaded * motor * adaptor,
                    per_cycle=[move(1, loaded, pair), spend(1, motor), spend(1, adaptor),
                               form(1, assembled)], publish_extent=True)


eb1, clip, pair, loaded = (
    cell.stock(cytosol, name, U) for name in (
        "mapre1_dimer", "clip170_dimer", "tip_eb1_clip170", "tip_eb1_clip170_dynactin",
    )
)
parts: tuple[Component, ...] = (
    TipCapture(eb1=eb1, clip=clip, lattice=polymer, pair=pair, scaffold=dynactin,
               loaded=loaded, motor=dynein, adaptor=bicd2, assembled=active),
    # The free EB1 dimer pool is spent by CLIP-170 capture here and by
    # l12_knstrn, l01_kif18b, l02_cep43_eb1, l01_map1b_eb, l01_gas2l2 and
    # l12_dsn1_knstrn. It had no allocation policy; its owner carries the
    # one policy, at the same 2/T ceiling as the pair and loaded shares.
    Access(pool=eb1).named("mapre1_dimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (eb1, clip, pair, loaded)}
