"""R-HSA-9646347, cytosolic aggregate engagement and complex release.

PMID 17785525 supports HDAC6-dependent disassembly and HSF1 release
in response to misfolded cargo. Supply a pretagged cohort and HSF1
to test this context. Use one VCP hexamer, one HDAC6, one HSP90AA1
dimer and one HSF1 equivalent per sensor. Exact occupancy is unknown.
The released HDAC6-cargo complex passes into l12_aggresome. The
recovered HSF1 cohort is counted separately from resting factor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_hdac6 import mobile
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vcp import hexamer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_aggresome import cargo
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AggregateSensor(Component):
    source = (
        "Pool assembly at the l09_ufd1 docking scale with unit partners. "
        "Assume a 2 T unoccupied residence as for FKBP8. Borrow l09_vcp "
        "one ATP equivalent per remodeling and unit encounter scales. "
        "Assume VCP and HSP90 can reenter their free pools immediately."
    )
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=binding * motor * adaptor * chaperone * factor,
        per_cycle=[spend(1, motor), spend(1, adaptor), spend(1, chaperone),
                   spend(1, factor), form(1, sensor)],
    )
    detach = cycle(rate=release * sensor,
                   per_cycle=[spend(1, sensor), form(1, motor), form(1, adaptor),
                              form(1, chaperone), form(1, factor)])
    bind = cycle(rate=capture * sensor * client,
                 per_cycle=[move(1, sensor, bound), spend(1, client)])
    remodel = cycle(
        rate=turnover * bound * atp,
        per_cycle=[spend(1, bound), move(1, atp, adp), form(1, pi), form(1, motor),
                   form(1, chaperone), form(1, released), form(1, cargo)],
        publish_extent=True,
    )


factor = cell.stock(cytosol, "resting_hsf1", U)
sensor = cell.stock(cytosol, "vcp_hdac6_hsp90_hsf1", U)
client = cell.stock(cytosol, "misfolded_polyub_aggregate", U)
bound = cell.stock(cytosol, "vcp_hdac6_hsp90_hsf1_aggregate", U)
released = cell.stock(cytosol, "released_hsf1", U)
route = AggregateSensor(
    motor=hexamer, adaptor=mobile, chaperone=empty, factor=factor, sensor=sensor,
    client=client, bound=bound, cargo=cargo, released=released, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
parts: tuple[Component, ...] = (
    route, Access(pool=mobile).named("mobile_hdac6_access"),
    Access(pool=hexamer).named("unloaded_vcp_access"), Access(pool=sensor).named("hsf1_sensor_access"),
    # Owner policy for resting HSF1, taken by sensor assembly here and by IER5:B55 in l05_b55_ier5.
    Access(pool=factor).named("resting_hsf1_access"),
    # Owner policy for the released monomer, taken by trimer assembly in
    # l02_dnajb1 and by nuclear HSP90 holding in l06_hsf1_hsp90.
    Access(pool=released).named("released_hsf1_access"),
)
# Closed short HSF1 pulse. Compare FKBP8 loading and HDAC6 recycling
# at fixed sensor inputs. Count all downstream aggregate stages in HDAC6.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, sensor, client, bound, released)}
