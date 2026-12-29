"""R-HSA-2466369 ATP5B is ATP5F1B (P06576). Compare an
NRF1:PPARGC1B-responsive promoter with ALAS1 and TFAM. Follow
matrix entry up to the existing MPP substrate, retaining explicit
presequence removal and three beta chains per F1 assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_alas1_promoter import beta
from runs.contributions.l03_mpp_beta import incoming
from runs.contributions.l03_tfam_promoter import nrf1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class RespiratoryTarget(Component):
    source = (
        "One NRF1 dimer and PGC-1 beta per promoter. Borrow ALAS1 "
        "unit encounter, turnover and expression scales. Assume "
        "permissive polymerase and export. Pool TOM and TIM transit "
        "into a one T delay with permissive potential and ATP."
    )
    factor: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    locus: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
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
    deliver = flow(source=precursor, target=imported, rate=turnover * precursor, publish_total=True)


locus = cell.stock(nucleus, "atp5f1b_promoter", U)
bound = cell.stock(nucleus, "atp5f1b_nrf1_ppargc1b", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "atp5f1b_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    RespiratoryTarget(factor=nrf1, coactivator=beta, locus=locus, bound=bound,
                      message=message, precursor=precursor, imported=incoming),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_atp5f1b"),
    tr.MessageDecay(message=message, inactive=inactive).named("atp5f1b_decay"),
)
# Compare MPP occupancy with and without accessible ATP5F1B at
# fixed PPARGC1B. Each completed cleavage releases one leader.
start: dict[Stock, Quantity] = {
    locus: 0 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
