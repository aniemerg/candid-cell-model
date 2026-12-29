"""Charge TBCA handoff against the existing tubulin cofactor pool.

Compare delayed versus coincident alpha availability. A waiting beta
can occupy the D site even without alpha. That site is unavailable to
the existing direct assembly route until dimer release. Count waiting
complexes toward beta, bound GTP and cofactor balance. Both routes
return assembly-ready dimers with two GTP after hydrolysis and exchange.
Here release precedes exchange, so scarce free GTP can delay supply
to IFT74 without preventing site recycling. Each resting dimer contains
one alpha GTP and one beta GDP. Each exchange releases one free GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_tbca import held, tbca
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tubulin_cct import sites, alpha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorTransfer(Component):
    source = (
        "R-HSA-389955 and PMID 8706133, transfer from A to D. Interpret "
        "one l12_tubulin_cct site as a D-containing catalytic set with "
        "E available. Resolve C on both D handoffs, leaving the separate "
        "direct pathway's catalytic set lumped. PMID 11847227, assume "
        "dilute TBCC-dependent completion 1/(U^2 T), recovering the "
        "previous rate at 1 U active C. Assume 2 T dwell at unit sites and no reverse "
        "transfer. Borrow PMID 10446175 hydrolysis accounting and the "
        "direct route's unit assembly timescale. Assume 2/T access limits "
        "and turnover only of unoccupied sites."
    )
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    catalyst: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    site_access = share(available, capacity=ceiling * available, grant=proportional)
    alpha_access = share(partner, capacity=ceiling * partner, grant=proportional)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    # R-HSA-389974. The beta nucleotide is already present. Assume net
    # forward exchange in a GTP-rich pulse, 1 T at unit soluble donor.
    completion = parameter(1 / (U * U * T), nonnegative=True)
    renewal = parameter(1 / (U * T), nonnegative=True)
    handoff = cycle(
        rate=transfer * donor * available,
        per_cycle=[spend(1, donor), spend(1, available), form(1, carrier), form(1, waiting)],
        publish_extent=True,
    )
    pair = cycle(
        rate=completion * catalyst * waiting * partner,
        per_cycle=[spend(1, waiting), spend(1, partner),
                   form(1, available), form(1, resting), form(1, pi)],
        publish_extent=True,
    )
    exchange = cycle(
        rate=renewal * resting * gtp,
        per_cycle=[spend(1, resting), spend(1, gtp), form(1, dimer), form(1, gdp)],
        publish_extent=True,
    )


waiting = cell.stock(cytosol, "tbcd_beta_tubulin_gtp", U)
tbcc = cell.stock(cytosol, "active_tbcc", U)
resting = cell.stock(cytosol, "tubulin_alpha_gtp_beta_gdp", U)
route = CofactorTransfer(
    donor=held, carrier=tbca, available=sites, waiting=waiting, partner=alpha.intermediate,
    catalyst=tbcc, resting=resting, dimer=soluble, gtp=gtp, gdp=gdp, pi=phosphate_c,
)
# Compare waiting D occupancy and IFT74 supply at equal GTP with
# varying active C. Liver total copies do not resolve this fraction.
parts: tuple[Component, ...] = (
    route,
    synthesis(tbcc, 0.05 * U / T, source="Balance the illustrative unit handoff capacity."),
    degradation(tbcc, 0.05 / T, source="Match pooled folding cofactors' 20 T lifetime."),
)
start: dict[Stock, Quantity] = {waiting: 0 * U, resting: 0 * U, tbcc: 1 * U}
