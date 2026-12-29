"""Human-GEM MAR07604 in the sn-2 oleoyl cohort only.

Interpret the CEPT1 alkenyl acceptor and its PC as sn-2 oleoyl here.
Compare LPEAT2 input at matched CDP-choline with and without free CMP.
Reverse transfer can feed the choline arm while restoring CDP-ethanolamine.
Count one vinyl backbone across intact PE, acceptor and PC, and one
cytidine across donor and CMP. Exclude the saturated ether in l10_ether_pe.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_lpeat2 import product
from runs.contributions.l03_slc25a36 import cmp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cept1 import active, ether
from runs.contributions.l12_sgpl1 import cdp_ethanolamine


class VinylTransfer(Component):
    source = (
        "Use the CEPT1 alternative of MAR07604 conditionally. PMC7397746 "
        "supports human ethanolamine transfer but alkyl data cannot set "
        "vinyl rates. Rat brain microsomes PMID 208359 motivate CMP-driven "
        "reversal by analogy only. Assume dilute ER access, buffered H+, "
        "and symmetric unit-input 1 T timescale from CEPT1 choline transfer "
        "as a neutral reference without measured equilibrium or selectivity."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    cmp: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    add = cycle(rate=forward * sites * donor * acceptor,
                per_cycle=[move(1, donor, cmp), move(1, acceptor, lipid)], publish_extent=True)
    remove = cycle(rate=reverse * sites * cmp * lipid,
                   per_cycle=[move(1, cmp, donor), move(1, lipid, acceptor)], publish_extent=True)


parts: tuple[Component, ...] = (
    VinylTransfer(sites=active, donor=cdp_ethanolamine, acceptor=ether, cmp=cmp_c, lipid=product),
    Access(pool=ether).named("er_vinyl_acceptor_access"),
)
start: dict[Stock, Quantity] = {}
