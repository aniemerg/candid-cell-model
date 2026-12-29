"""R-HSA-6809003, PMID 9380700. Resolve a COPI-positive ERGIC
subset binding dynein and dynactin. Choose ANK3 among event
alternatives. Use l02_lman1 released proCTSZ as a luminal tracer
without claiming a specific motor interaction. Separate the empty
lectin return and leave the effective bulk transit route available.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman1 import released, golgi
from runs.contributions.l06_ank3 import ank3
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_bet1 import complete
from runs.contributions.l11_copi import active, free
from runs.contributions.l11_dynactin import dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InwardCarrier(Component):
    source = (
        "Assume one tracer, coat slot, ankyrin, dynein and dynactin "
        "per loaded unit. Borrow LMAN1 ARF-dependent capture scale "
        "with rapid ARF reuse and unresolved GTP costs. Assume 1 T "
        "motor capture and transit at unit partners on abundant "
        "tracks, 2 T coat escape. One ATP per representative step. "
        "Use BET1 capacity at the l11_bet1 fusion scale."
    )
    tracer: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    arf: Stock = reads_amount(U)
    linker: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    destination: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    coat_rate = parameter(0.5 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    fusion = parameter(1.6 / (U * T), nonnegative=True)
    pack = cycle(rate=coat_rate * tracer * coat * arf * linker,
                 per_cycle=[move(1, tracer, coated), spend(1, coat), spend(1, linker)])
    unpack = cycle(rate=release * coated,
                   per_cycle=[move(1, coated, tracer), form(1, coat), form(1, linker)])
    recruit = cycle(rate=binding * coated * motor * scaffold * track / (1 * U + track),
                    per_cycle=[move(1, coated, moving), spend(1, motor), spend(1, scaffold)])
    arrive = cycle(rate=transit * moving * atp,
                   per_cycle=[move(1, moving, arrived), form(1, motor), form(1, scaffold),
                              form(1, linker), form(1, coat), move(1, atp, adp), form(1, pi)])
    fuse = flow(source=arrived, target=destination, rate=fusion * arrived * snare, publish_total=True)


coated, moving, arrived = (cell.stock(cytosol, key, U) for key in (
    "ergic_proctsz_copi_ank3", "ergic_proctsz_copi_ank3_dynein_dynactin", "cis_docked_proctsz",
))
parts: tuple[Component, ...] = (
    InwardCarrier(tracer=released, coat=free, arf=active, linker=ank3, coated=coated, motor=dynein,
                  scaffold=dynactin, moving=moving, track=polymer, arrived=arrived, snare=complete,
                  destination=golgi, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=released).named("ergic_proctsz_access"),
    Access(pool=coated).named("ergic_ank3_access"),
    # Direct fusion here and matrix tethering in l11_copi_cis_tether both draw on arrivals.
    Access(pool=arrived).named("cis_docked_proctsz_access"),
)
# Compare empty LMAN1 return and BICD2 transport across ANK3 pulses.
# Only moving holds dynein and dynactin. Both coated forms hold COPI.
start: dict[Stock, Quantity] = {s: 0 * U for s in (coated, moving, arrived)}
