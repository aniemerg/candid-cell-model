"""PMID 25753039, primary endothelial junctions. ZO-1 supports
junctional active myosin II over stress fiber localization. Select
MYH9 with one MYL12B serine phosphate as a representative motor.
Read linked ACTB as a proxy for organized junctional tracks in the
dilute motor limit, without requiring direct TJP1-MYH9 binding.

At equal MLCK and ACTB vary junction sites. Compare junctional vs
bulk motor ATP use and availability for a second phosphate. Each
local motor retains one head unit, both light chains and one phosphate.
Link abundance stays in the claudin model. No force conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_tjp1 import linked
from runs.contributions.l12_mylk_mrlc import single, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionMotor(Component):
    source = (
        "Borrow TJP1 link association 0.25/(U T) and departure 1/T. "
        "Assume editing follows return. Use MYLK motor cycling at "
        "1/(U T) and half-maximal track access at 1 U linked ACTB."
    )
    links: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    cycling = parameter(1 / (U * T), nonnegative=True)
    arrive = flow(source=mobile, target=local, rate=capture * mobile * links)
    leave = flow(source=local, target=mobile, rate=release * local)
    work = cycle(rate=cycling * local * atp * links / (1 * U + links),
                 per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


local = cell.stock(cytosol, "junctional_myh9_myl6_myl12b_ps20", U)
parts: tuple[Component, ...] = (
    JunctionMotor(links=linked, mobile=single, local=local, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {local: 0 * U}
