"""An optional pool of ILK-LIMS2 sets partitions between two parvins.

R03 CPX-10314 Description and Complex properties, inferred by paralogy
(ECO:0005546). PMID 15284246 reports mutually exclusive ILK association
with alpha- and beta-parvin in human cells. Assume the same exclusion for
LIMS2-containing sets. One effective set per complex is a bookkeeping
choice, since the three (0) multiplicities are unresolved.

Compare equal ILK-LIMS2 and PARVA pulses with or without PARVB. Alpha
assembly feeds the existing CPX-10313 pool. In the absence of turnover,
new free and bridged complexes of both types plus unallocated sets equal
the original pulse. Each bridge retains two ACTB equivalents.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l01_ipp as ipp
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParvinChoice(Component):
    source = (
        "PMID 15284246. Model mutually exclusive assembly on a limited "
        "cohort with negligible parvin exchange or turnover over 4 T. "
        "Use equal illustrative capture "
        "rates at matched amounts, 1/T at 1 U, capped at 2/T combined."
    )
    scaffold: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    with_alpha: Stock = reads_amount(U)
    with_beta: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    alpha_capture = parameter(1 / (U * T), nonnegative=True)
    beta_capture = parameter(1 / (U * T), nonnegative=True)
    assemble_alpha = cycle(
        rate=alpha_capture * scaffold * alpha,
        per_cycle=[spend(1, scaffold), spend(1, alpha), form(1, with_alpha)],
        publish_extent=True,
    )
    assemble_beta = cycle(
        rate=beta_capture * scaffold * beta,
        per_cycle=[spend(1, scaffold), spend(1, beta), form(1, with_beta)],
        publish_extent=True,
    )


scaffold = cell.stock(cytosol, "ilk_lims2_sets", U)
alpha = cell.stock(cytosol, "mobile_parva", U)
beta = cell.stock(cytosol, "mobile_parvb", U)
free = cell.stock(cytosol, "cpx10314_available", U)
bridged = cell.stock(cytosol, "cpx10314_actb_pair", U)
choice = ParvinChoice(scaffold=scaffold, alpha=alpha, beta=beta, with_alpha=ipp.free, with_beta=free)
# Borrow CPX-10313's 0.6/(U² T) and 0.25/T by paralogy. PMID 30367047
# concerns alpha-parvin. Beta kinetics and Cas recruitment remain unknown.
adhesion = ipp.AdhesionBridges(mobile=free, polymer=filament, bridges=bridged).named("ipp_beta")
parts: tuple[Component, ...] = (choice, adhesion)
# No supplemental ILK-LIMS2 pulse by default. Parvin starts are synthetic.
start: dict[Stock, Quantity] = {
    scaffold: 0 * U, alpha: 1 * U, beta: 1 * U, free: 0 * U, bridged: 0 * U,
}
