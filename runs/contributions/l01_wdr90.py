"""Compare POC5 retention and augmin allocation across WDR90 pulses.

Use the POC1B-positive wall proxy from l12_fam161a. That baseline
still permits recruitment. Additional local capture redirects free
FAM161A into the same exchangeable cohort with one exit owner.
Count WDR90 in mobile and wall states. No new wall material.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_ccdc15 import built
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fam161a import mobile, localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InnerSupport(Component):
    source = (
        "Q96KV7 PMID 32946374 human centriolar wall localization and "
        "inner scaffold dependence. Assume excess wall contacts, 1 U "
        "half-scale and 2 T residence as for FAM161A. Treat support as "
        "an added 1/T arrival hazard at unit local WDR90, without "
        "requiring a direct protein pair or reciprocal POC1B effects."
    )
    available: Stock = reads_amount(U)
    wall: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    mobile_fam: Stock = reads_amount(U)
    local_fam: Stock = reads_amount(U)
    binding = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    support = parameter(1 / (U * T), nonnegative=True)
    dock = flow(source=available, target=resident, rate=binding * available * wall / (1 * U + wall))
    leave = flow(source=resident, target=available, rate=off * resident)
    recruit = flow(source=mobile_fam, target=local_fam, rate=support * resident * mobile_fam,
                   publish_total=True)


free = cell.stock(cytosol, "free_wdr90", U)
resident = cell.stock(cytosol, "wall_wdr90", U)
parts: tuple[Component, ...] = (
    InnerSupport(available=free, wall=built, resident=resident, mobile_fam=mobile, local_fam=localized),
    Access(pool=mobile).named("mobile_fam161a_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, resident: 0 * U}
