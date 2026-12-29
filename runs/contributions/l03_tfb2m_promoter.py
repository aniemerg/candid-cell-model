"""R-HSA-2466367, PMIDs 18343819 and 15684387. Resolve the same
GABP and HCF-1 recruitment choices at TFB2M as at TFB1M. Use
equal rates as a comparison. Select only the fraction of translated
TFB2M available for the weaker 12S modification branch of l03_tfb1m.
The fraction entering POLRMT initiation is unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l03_gabp import dimer
from runs.contributions.l03_hcfc1 import PromoterCoactivation, hcf
from runs.contributions.l03_tfam_promoter import nrf1, prc
from runs.contributions.l03_tfb1m import minor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Tfb2Recruitment(Component):
    source = (
        "Resolve coactivator-dependent increment only. Borrow TFB1M "
        "tetramer association, release and import scales. Count "
        "one processed matrix site per translated precursor in this cohort."
    )
    gabp: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * gabp * gabp * promoter,
                 per_cycle=[spend(2, gabp), move(1, promoter, occupied)], publish_extent=True)
    reset = cycle(rate=turnover * occupied,
                  per_cycle=[form(2, gabp), move(1, occupied, promoter)], publish_extent=True)
    deliver = flow(source=precursor, target=enzyme, rate=turnover * precursor, publish_total=True)


promoter, occupied, bound = (
    cell.stock(nucleus, name, U) for name in (
        "tfb2m_promoter", "tfb2m_gabp_tetramer", "tfb2m_gabp_hcfc1_pprc1_nrf1",
    )
)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "tfb2m_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    Tfb2Recruitment(gabp=dimer, promoter=promoter, occupied=occupied, precursor=precursor, enzyme=minor),
    PromoterCoactivation(hcf=hcf, prc=prc, nrf1=nrf1, site=occupied, bound=bound,
                         message=message).named("tfb2m_coactivation"),
    Access(pool=occupied).named("tfb2m_gabp_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_tfb2m"),
    tr.MessageDecay(message=message, inactive=inactive).named("tfb2m_decay"),
)
# Vary accessible TFB2M loci and follow 12S first transfer at fixed
# GABP. The two promoter complexes each retain two GABP pairs.
start: dict[Stock, Quantity] = {
    promoter: 0 * U, occupied: 0 * U, bound: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, precursor: 0 * U,
}
