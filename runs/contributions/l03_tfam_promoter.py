"""R-HSA-1592249 PMIDs 18343819 and 11340167. Model a coactivated
TFAM promoter with one NRF1 homodimer, one PPRC1 and one GABP
heterodimer. PPRC1 acts through NRF1. Stoichiometry and coincident
occupancy are assumptions for this branch, excluding basal expression.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_tfam import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class TfamPromoter(Component):
    source = (
        "Borrow TFB1M unit encounter, residence, message supply and "
        "import scales. Pool transcription, processing and export. "
        "Assume available polymerase and import machinery."
    )
    nrf1: Stock = reads_amount(U)
    prc: Stock = reads_amount(U)
    gabp: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=k * nrf1 * prc * gabp * promoter,
                 per_cycle=[spend(1, nrf1), spend(1, prc), spend(1, gabp), move(1, promoter, bound)],
                 publish_extent=True)
    release = cycle(rate=turnover * bound,
                    per_cycle=[form(1, nrf1), form(1, prc), form(1, gabp), move(1, bound, promoter)],
                    publish_extent=True)
    transcribe = flow(source=external("implicit_nucleotides"), target=message,
                      rate=turnover * bound, publish_total=True)
    deliver = flow(source=precursor, target=protein, rate=turnover * precursor, publish_total=True)


nrf1, prc, promoter, bound = (
    cell.stock(nucleus, name, U) for name in (
        "nrf1_homodimer", "pprc1", "tfam_promoter", "tfam_promoter_nrf1_prc_gabp",
    )
)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "tfam_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    TfamPromoter(nrf1=nrf1, prc=prc, gabp=dimer, promoter=promoter, bound=bound,
                 message=message, precursor=precursor, protein=free),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_tfam"),
    tr.MessageDecay(message=message, inactive=inactive).named("tfam_decay"),
    Access(pool=dimer).named("gabp_dimer_access"),
    *(p for factor, name in ((nrf1, "nrf1_dimer"), (prc, "pprc1")) for p in (
        Access(pool=factor).named(name + "_access"),
        synthesis(factor, 0 * U / T, source="Optional nuclear pulse."),
        degradation(factor, 0.1 / T, source="Borrow GABP free lifetime of 10 T."),
    )),
)
# Vary PPRC1 with finite GABP and TFAM sites. Compare TFB1M output
# and DNA protection. Bound plus free promoter stays constant.
start: dict[Stock, Quantity] = {
    nrf1: 0 * U, prc: 0 * U, promoter: 1 * U, bound: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
