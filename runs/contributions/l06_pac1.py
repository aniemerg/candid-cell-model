"""Compare VIPR1 occupancy and cyclase response during one PACAP27
pulse at matched Gs. Sum both receptor-bound pools and free peptide.
Only PAC1-positive surface cohorts engage this branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l10_vipr1 as vip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PacOne(vip.PeptideExchange):
    source = (
        "P41586 PMID 32004469 and doi:10.1038/s41467-022-34629-3 "
        "PAC1 receptor peptide recognition and Gs coupling. Resolve "
        "PACAP27 only. Borrow VPAC1 1/(U T) association, 1/T release "
        "and 1/(U^2 T) exchange for a matched comparison. Assume fixed "
        "receptor cohort before trafficking and 2/T shared peptide access."
    )


class PeptideAccess(Component):
    source = "Assume enough access for two equal unit receptor cohorts."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


surface = cell.stock(cytosol, "free_adcyap1r1_surface", U)
bound = cell.stock(cytosol, "pacap27_adcyap1r1_surface", U)
parts: tuple[Component, ...] = (
    PeptideAccess(available=vip.pacap),
    PacOne(ligand=vip.pacap, receptor=surface, bound=bound, assembled=vip.trimer,
           alpha=vip.active, beta_gamma=vip.partner, donor=vip.gtp, released=vip.gdp),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U}
