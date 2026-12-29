"""R-HSA-1592245 infers NRF1 and PPARGC1B coactivation from mouse.
Follow the inducible increment in a hepatic setting. PMID 15496594
rat ALAS1 in quail cells supports heme inhibition of import. Borrow
only that direction with accessible cytosolic heme as a proxy,
separate from heme-sensitive mature protein turnover in l03_alas1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_alas1 import active
from runs.contributions.l03_gower import heme
from runs.contributions.l03_tfam_promoter import nrf1
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AlasCoactivation(Component):
    source = (
        "One NRF1 dimer and one PGC-1 beta per active promoter. "
        "Borrow TFAM expression and delivery rates with unit heme "
        "inhibitory midpoint. Assume adequate PLP and one mature "
        "active site per imported chain under rapid dimerization."
    )
    factor: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    locus: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=k * factor * coactivator * locus,
                 per_cycle=[move(1, locus, bound), spend(1, factor), spend(1, coactivator)],
                 publish_extent=True)
    reset = cycle(rate=turnover * bound,
                  per_cycle=[move(1, bound, locus), form(1, factor), form(1, coactivator)],
                  publish_extent=True)
    express = flow(source=external("implicit_nucleotides"), target=message,
                   rate=turnover * bound, publish_total=True)
    mature = flow(source=precursor, target=enzyme,
                  rate=turnover * precursor * (1 * U) / (1 * U + heme), publish_total=True)


beta = cell.stock(nucleus, "ppargc1b", U)
locus = cell.stock(nucleus, "alas1_promoter", U)
bound = cell.stock(nucleus, "alas1_nrf1_ppargc1b", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "alas1_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    AlasCoactivation(factor=nrf1, coactivator=beta, locus=locus, bound=bound, message=message,
                     precursor=precursor, enzyme=active, heme=heme),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_alas1"),
    tr.MessageDecay(message=message, inactive=inactive).named("alas1_decay"),
    Access(pool=beta).named("ppargc1b_access"),
    synthesis(beta, 0 * U / T, source="Optional nuclear coactivation pulse."),
    degradation(beta, 0.1 / T, source="Borrow free PPRC1 lifetime."),
)
# Compare ALA synthesis and TFAM induction at limiting NRF1.
# Each additional ALAS1 translation yields one precursor or imported site.
start: dict[Stock, Quantity] = {
    beta: 0 * U, locus: 1 * U, bound: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
