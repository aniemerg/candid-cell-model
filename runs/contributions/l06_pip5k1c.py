"""Competing Golgi catenin cargos draw on one kinase cohort. Follow
arrival at ANK3 and count each cargo with its respective kinase-bound form.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_procdh1 as cargo
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiCadherinSorting(Component):
    source = (
        "Reactome R-HSA-9935209 Golgi complex. Ling et al PMID 17261850 "
        "epithelial PIPKI-gamma binding and AP1B trafficking. Assume one "
        "kinase per tail, permissive adaptor and processing, kinase recycled "
        "on handoff. Resolve cleavage separately and lump export into 2 T residence. "
        "Assume unit binding and phosphorylation rates at 1 U inputs. "
        "PIP2 production is local, no fixed lipid cost per vesicle."
    )
    free: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    pi4p: Stock = reads_amount(U)
    pip2: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=bind * free * beta, per_cycle=[spend(1, free), move(1, beta, first)])
    recruit = cycle(rate=bind * free * gamma, per_cycle=[spend(1, free), move(1, gamma, second)])
    export_beta = cycle(rate=transit * first, per_cycle=[form(1, free), move(1, first, delivered)],
                        publish_extent=True)
    export_gamma = cycle(rate=transit * second, per_cycle=[form(1, free), move(1, second, other)])
    phosphorylate = cycle(rate=activity * (first + second) * pi4p * atp,
                          per_cycle=[move(1, pi4p, pip2), move(1, atp, adp)], publish_extent=True)


free, first, second, pi4p, pip2 = (
    cell.stock(cytosol, "golgi_" + name, U) for name in (
        "pip5k1c", "cdh1_ctnnb1_pip5k1c", "cdh1_jup_pip5k1c", "pi4p", "pi45p2",
    )
)
immature_beta = cell.stock(cytosol, "surface_procdh1_ctnnb1", U)
immature_gamma = cell.stock(cytosol, "surface_procdh1_jup", U)
ready_beta = cell.stock(cytosol, "tgn_procdh1_ctnnb1", U)
ready_gamma = cell.stock(cytosol, "tgn_procdh1_jup", U)
parts: tuple[Component, ...] = (
    GolgiCadherinSorting(free=free, beta=cargo.golgi_beta, gamma=cargo.golgi_gamma,
                         first=first, second=second, delivered=ready_beta, other=ready_gamma,
                         pi4p=pi4p, pip2=pip2, atp=atp_c, adp=adp_c),
    synthesis(free, 0.05 * U / T, source="Assume unit available kinase at baseline."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime and protected complexes."),
)
start: dict[Stock, Quantity] = {ready_beta: 0 * U, ready_gamma: 0 * U, immature_beta: 0 * U, immature_gamma: 0 * U, free: 1 * U, first: 0 * U, second: 0 * U, pi4p: 1 * U, pip2: 0 * U}
