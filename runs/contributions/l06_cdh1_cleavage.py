"""Compare total and adhesive-eligible delivery at equal ER input.
Each cleavage releases one prodomain. Both cargo forms recycle PIP5K1C.
Only mature beta pairs enter the resolved junctional ANK3 cohort. This
restriction does not infer a loss of tail binding in uncleaved cadherin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l06_pip5k1c as sorting
from runs.contributions.l06_ank3 import pair
from runs.contributions.l06_procdh1 import alternative
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiProdomainRemoval(Component):
    source = (
        "Reactome R-HSA-9816275. Bessonnard et al 2015 human HepG2 "
        "supports FURIN and PCSK7. Ozawa and Kemler 1990 distinguish "
        "adhesion from presentation. Assume both catenin alternatives "
        "expose the same site while sorted. Equal 1/(U T) activities, "
        "2/T precursor access and equal export delays are estimates."
    )
    furin: Stock = reads_amount(U)
    pcsk7: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    first_access = share(beta, capacity=ceiling * beta, grant=proportional)
    second_access = share(gamma, capacity=ceiling * gamma, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    _cut = activity * (furin + pcsk7)
    cut_beta = cycle(rate=_cut * beta, per_cycle=[move(1, beta, first), form(1, peptide)])
    cut_gamma = cycle(rate=_cut * gamma, per_cycle=[move(1, gamma, second), form(1, peptide)])
    arrive = cycle(rate=sorting.parts[0].transit * first,
                   per_cycle=[move(1, first, surface), form(1, kinase)], publish_extent=True)
    deliver = cycle(rate=sorting.parts[0].transit * second,
                    per_cycle=[move(1, second, other), form(1, kinase)], publish_extent=True)


class ConvertaseAccess(Component):
    source = (
        "Scale simultaneous requests on a convertase pool in proportion to "
        "demand above a finite ceiling, as elsewhere in this cell."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


furin, pcsk7, first, second, peptide = (
    cell.stock(cytosol, "golgi_" + name, U) for name in (
        "active_furin", "active_pcsk7", "mature_cdh1_beta_kinase",
        "mature_cdh1_gamma_kinase", "cdh1_prodomain",
    )
)
ready_beta = cell.stock(cytosol, "tgn_mature_cdh1_ctnnb1", U)
ready_gamma = cell.stock(cytosol, "tgn_mature_cdh1_jup", U)
parts: tuple[Component, ...] = (
    GolgiProdomainRemoval(furin=furin, pcsk7=pcsk7, beta=sorting.first, gamma=sorting.second,
                          first=first, second=second, peptide=peptide, kinase=sorting.free,
                          surface=ready_beta, other=ready_gamma),
    *(rule for enzyme in (furin, pcsk7) for rule in (
        synthesis(enzyme, 0.025 * U / T, source="Assume equal 0.5 U convertase cohorts."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T active Golgi residence."),
    )),
    # The Golgi furin pool is now requested by its own loss and by the
    # plasma-membrane partition of l07_furin_surface, following PMID 15100235,
    # which places furin at the surface as well as the Golgi. Its one
    # allocation policy belongs here, with its declaration and start. The
    # prodomain removal above reads it and does not spend it.
    ConvertaseAccess(pool=furin).named("golgi_active_furin_access"),
)
start: dict[Stock, Quantity] = {
    ready_beta: 0 * U, ready_gamma: 0 * U, furin: 0.5 * U, pcsk7: 0.5 * U, first: 0 * U, second: 0 * U, peptide: 0 * U,
}
