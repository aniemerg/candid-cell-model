"""Q9P2M4. PMID 26711178 mammalian TBC1D14 recruitment of
TRAPP to Rab11 membranes, Rab1 activation and ATG9 distribution.
Choose the same Rab11B scaffold as ULK1 capture. Follow a separate
early Golgi detour for the SNX4-accessible cohort. No TBC GAP
activity assigned. Compare ULK1 retention and assembly site completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_snx30 import resident, mobile
from runs.contributions.l11_tbc1d14 import docked
from runs.contributions.l11_trappiii import gef, inactive, rab, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AtgReturn(Component):
    source = (
        "Assume TRAPPIII can redistribute from early Golgi and competes "
        "with ULK1. Borrow TBC1D14 encounter 1/(U T) and release 1/T. "
        "Assign one Rab1 exchange per ATG9A patch, GDP before GTP at "
        "TRAPPIII unit-input rates. Pool transport and fusion with GTP "
        "capture, then assume 1 T remobilization from early Golgi."
    )
    scaffold: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * scaffold * gef,
                    per_cycle=[move(1, scaffold, platform), spend(1, gef)])
    detach = cycle(rate=off * platform, per_cycle=[move(1, platform, scaffold), form(1, gef)])
    select = cycle(rate=binding * patch * platform,
                   per_cycle=[move(1, patch, carrier), spend(1, platform)])
    abort = cycle(rate=off * carrier, per_cycle=[move(1, carrier, patch), form(1, platform)])
    strip = cycle(rate=exchange * resting * carrier,
                  per_cycle=[move(1, carrier, empty), spend(1, resting), form(1, gdp)])
    arrive = cycle(rate=exchange * empty * gtp,
                   per_cycle=[move(1, empty, golgi), spend(1, gtp), form(1, active),
                              form(1, scaffold), form(1, gef)], publish_extent=True)
    forward = flow(source=golgi, target=mobile, rate=transit * golgi)


platform, carrier, empty, golgi = (
    cell.stock(cytosol, name, U) for name in (
        "rab11b_tbc1d14_trappiii", "rab11b_tbc1d14_trappiii_atg9a",
        "rab11b_tbc1d14_trappiii_atg9a_empty_rab1b", "early_golgi_atg9a",
    )
)
# First three states each reserve a scaffold and GEF. Last three
# include ATG9A. Only empty reserves a nucleotide-free Rab1B.
parts: tuple[Component, ...] = (
    AtgReturn(scaffold=docked, gef=gef, platform=platform, patch=resident, carrier=carrier,
              resting=inactive, empty=empty, active=rab, gdp=gdp, gtp=gtp, golgi=golgi, mobile=mobile),
    Access(pool=platform).named("tbc1d14_trappiii_access"),
    Access(pool=carrier).named("tbc1d14_atg9a_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (platform, carrier, empty, golgi)}
