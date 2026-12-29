"""O76031, PMID 22841477. Human CLPX enhanced TFAM binding in
vitro without evidence for TFAM degradation by CLPX. Represent
transient assisted engagement of a vacant site, conditional on
unmarked TFAM. Retain spontaneous packaging, kinase action and
LONP1 loss. No CLPP recruitment or new DNA sites.

At matched sites and free TFAM compare occupied positions and
ALAS1 retirement with varied CLPX availability. Count held once
for the site, TFAM and CLPX ring until commitment or escape.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_clpx import active, atp_m, adp_m, phosphate
from runs.contributions.l03_tfam import free, site, protected
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AssistedPackaging(Component):
    source = (
        "Assume a 1 T unit encounter, 2 T escape and one ATP per "
        "committed remodeling as in CLPX-assisted ALAS2. Neither "
        "a stable ternary assembly nor TFAM-specific ATP cost was measured."
    )
    ring: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U*U*T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U*T), nonnegative=True)
    bind = cycle(rate=capture * ring * factor * site,
                 per_cycle=[move(1, factor, held), spend(1, site), spend(1, ring)])
    abort = cycle(rate=escape * held,
                  per_cycle=[move(1, held, factor), form(1, site), form(1, ring)])
    finish = cycle(rate=turnover * held * atp,
                   per_cycle=[move(1, held, product), form(1, ring), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


held = cell.stock(matrix, "clpx_tfam_site_encounter", U)
parts: tuple[Component, ...] = (
    AssistedPackaging(ring=active, factor=free, site=site, held=held, product=protected,
                      atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=site).named("tfam_site_choice"),
    Access(pool=held).named("clpx_tfam_escape"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
