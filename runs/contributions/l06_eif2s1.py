"""Substitute free subunits for the preassembled alpha-gamma pulse.
At matched beta compare alpha supply against downstream eIF2 exchange
and template initiation. Count one alpha and one GTP-bearing gamma per
pair and per newly assembled ready trimer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_eif2s3 import alpha_gamma
from runs.contributions.l10_cyclase import gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TranslationFactorPair(Component):
    source = (
        "P05198 GO:0005850, PMID 23063529 identifies gamma as eIF2 core. "
        "Resolve an optional alpha-first assembly order with one GTP on "
        "gamma before beta joins. Other eIF2 trimer pools unchanged. "
        "Assume 1 T loading at 1 U GTP, then 1 T capture at 0.125 U "
        "partner as for beta recruitment. Allow 3/T free subunit exits. "
        "The two hepatocyte half-lives from PMID 29449567 are gene-level "
        "hours, not measurements of free alpha lifetime on this scale."
    )
    alpha: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    alphas = share(alpha, capacity=ceiling * alpha, grant=proportional)
    gammas = share(gamma, capacity=ceiling * gamma, grant=proportional)
    loading = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(8 / (U * T), nonnegative=True)
    load = cycle(rate=loading * gamma * nucleotide,
                 per_cycle=[move(1, gamma, loaded), spend(1, nucleotide)])
    assemble = cycle(rate=binding * alpha * loaded,
                     per_cycle=[move(1, loaded, pair), spend(1, alpha)], publish_extent=True)


alpha = cell.stock(cytosol, "free_eif2s1", U)
gamma = cell.stock(cytosol, "free_eif2s3", U)
loaded = cell.stock(cytosol, "eif2s3_gtp", U)
assembly = TranslationFactorPair(alpha=alpha, gamma=gamma, nucleotide=gtp,
                                 loaded=loaded, pair=alpha_gamma)
parts: tuple[Component, ...] = (assembly, *(
    rule for subunit in (alpha, gamma) for rule in (
        synthesis(subunit, 0 * U / T, source="Optional free subunit cohort."),
        degradation(subunit, 0.05 / T, source="Assume 20 T unassembled lifetime."),
    )
))
start: dict[Stock, Quantity] = {alpha: 0 * U, gamma: 0 * U, loaded: 0 * U}
