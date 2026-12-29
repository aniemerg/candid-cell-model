"""PACAP27 occupancy recruits the shared Gs exchange route.

Compare peptide absent and present at equal supplied Gs and beta-gamma
(l12_adrb2). Observe beta1 exchange and cyclase output in l06_adrb1.
Free plus bound peptide and receptor each close over a short surface pulse
before trafficking or turnover. Only l12_adrb2 hydrolyzes active Gs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeptideExchange(Component):
    source = (
        "R03 P32241 row 239905 IDA, PMID 36385145 cryo-EM of the "
        "PACAP27-VPAC1R-Gs complex supports one ligand per receptor. "
        "Assume unit U dissociation midpoint and 1 T residence time. "
        "Borrow beta1 effective exchange constant in U^-2 T^-1 without "
        "resolving transient empty Gs. No claim of equal cellular potency."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta_gamma: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, bound)])
    release = cycle(rate=dissociation * bound,
                    per_cycle=[form(1, ligand), move(1, bound, receptor)])
    exchange = cycle(
        rate=activity * bound * assembled * donor,
        per_cycle=[move(1, assembled, alpha), form(1, beta_gamma), move(1, donor, released)],
        publish_extent=True,
    )


pacap = cell.stock(cytosol, "extracellular_pacap27", U)
surface = cell.stock(cytosol, "free_vipr1_surface", U)
bound = cell.stock(cytosol, "pacap27_vipr1_surface", U)
pulse = PeptideExchange(ligand=pacap, receptor=surface, bound=bound, assembled=trimer,
                        alpha=active, beta_gamma=partner, donor=gtp, released=gdp)
parts: tuple[Component, ...] = (pulse,)
# Illustrative receptor-positive membrane with no exogenous stimulus by default.
start: dict[Stock, Quantity] = {pacap: 0 * U, surface: 1 * U, bound: 0 * U}
