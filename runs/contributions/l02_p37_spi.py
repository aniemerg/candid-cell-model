"""PMID 33058883 and doi:10.15252/embj.2022113110 support
ubiquitin-independent removal of inhibitor-3 from SDS22:PP1:I3.
Use existing adaptor-loaded VCP hexamers, separate from the
UBXN2A route. Track inhibitor extraction and effective final release
of PP1 together. No degradation or ubiquitin requirement inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ubxn2b import bound37, bound47, atp_c, adp_c, phosphate_c
from runs.contributions.l09_pp1 import intermediate, released
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpiExtraction(Component):
    source = (
        "Borrow UBXN2A 1/(U T) capture and ATP dependence. One "
        "effective hydrolysis per event abstracts multiple ATPase "
        "steps. Retain adaptor on VCP after processing."
    )
    complexed: Stock = reads_amount(U)
    spi: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pp1: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    extraction = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * complexed * spi,
                 per_cycle=[move(1, complexed, engaged), spend(1, spi)])
    strip = cycle(rate=extraction * engaged * atp,
                  per_cycle=[move(1, engaged, complexed), form(1, pp1), form(1, inhibitor),
                             form(1, helper), move(1, atp, adp), form(1, pi)], publish_extent=True)


i3 = cell.stock(cytosol, "extracted_pp1_inhibitor_3", U)
sds = cell.stock(cytosol, "released_spi_sds22", U)
parts: tuple[Component, ...] = (Access(pool=intermediate).named("spi_access"),)
start: dict[Stock, Quantity] = {i3: 0 * U, sds: 0 * U}
for name, motor in (("p37", bound37), ("p47", bound47)):
    engaged = cell.stock(cytosol, "vcp_" + name + "_spi", U)
    start[engaged] = 0 * U
    parts += (
        Access(pool=motor).named(name + "_vcp_access"),
        SpiExtraction(complexed=motor, spi=intermediate, engaged=engaged, pp1=released,
                      inhibitor=i3, helper=sds, atp=atp_c, adp=adp_c, pi=phosphate_c).named(name + "_spi"),
    )
# Compare centrosomal Aurora A mobilization with increasing SPI.
# Each engaged state holds a hexamer, one adaptor equivalent and
# one PP1 unit. Only these two routes contribute to I3 and SDS22.
