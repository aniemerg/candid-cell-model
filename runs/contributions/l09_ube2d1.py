"""A finite nuclear E2 pool feeds the two H3 transfer events.

R03 P51668 row 296940 IDA. Recombinant chromatin experiments
(Mol Cell 2018, PII S1097276518307998) identify UbcH5a/UBE2D1 in
UHRF1-dependent H3 ubiquitylation. Allocate existing donor packages
to a competent UHRF1–E2 state before transfer. This is effective
recruitment of precharged E2 from the shared budget, not E2-to-E2
transthiolation. The pool counts available dedicated catalytic sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_uhrf1 as h
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Activation(Component):
    source = (
        "P51668 GO:0004842. Assume a 1 T delay at unit inputs to "
        "allocate an already charged donor to one E2 site. Upstream "
        "ubiquitin activation and its energy cost precede the pulse."
    )
    site: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=activity * site * package,
                    per_cycle=[spend(1, site), spend(1, package), form(1, charged)])


class H3Transfer(Component):
    source = (
        "PII S1097276518307998. Assume the same effective encounter law "
        "for the first and second marks as in the pooled nuclear route."
    )
    ligase: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * charged * tail,
                per_cycle=[spend(1, charged), spend(1, tail), form(1, site), form(1, marked)],
                publish_extent=True)


site = cell.stock(nucleus, "free_ube2d1", U)
charged = cell.stock(nucleus, "charged_ube2d1", U)
activation = Activation(site=site, package=nuclear_donor, charged=charged)
first = H3Transfer(ligase=h.enzyme, charged=charged, site=site,
                   tail=h.tail, marked=h.single).named("h3_k23_transfer")
second = H3Transfer(ligase=h.enzyme, charged=charged, site=site,
                    tail=h.single, marked=h.dual).named("h3_k18_transfer")
parts: tuple[Component, ...] = (
    activation, first, second, Access(pool=site).named("ube2d1_access"),
    Access(pool=charged).named("charged_ube2d1_access"),
    synthesis(site, 0.025 * U / T, source="Assume supply maintaining 0.25 U idle sites."),
    degradation(site, 0.1 / T, source="Assume 10 T free lifetime. Charged sites are protected."),
)
# Add charged to H3 marks for the cumulative donor draw. Reader binding
# preserves both marks. Free plus charged changes only by supply and loss.
start: dict[Stock, Quantity] = {site: 0.25 * U, charged: 0 * U}
