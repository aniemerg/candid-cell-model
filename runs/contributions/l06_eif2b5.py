"""Q13144. Mammalian eIF2B epsilon can exchange nucleotide in isolation
(PMID 11323413). Form gamma-epsilon and beta-delta pairs before
tetramer assembly. Supply these chains instead of initial partner sets.
The original l05_eif2b2 route still handles preallocated sets.
Each tetramer retains one epsilon and each decamer retains two.
Only the assembled decamer uses the existing phospho-eIF2 inhibition.

Compare early eIF2 reloading before and after partner capture at equal
total epsilon. Free activity increases in the gamma pair. The
shared decamer route resumes exchange after partner allocation. Each additional
exchange replaces one bound GDP with GTP without hydrolysis here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_eif2b2 as beta, l10_cyclase as g
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EpsilonEntry(Component):
    source = (
        "Borrow beta assembly coefficient and GTPPartition exchange law. "
        "Assume weak activity of isolated epsilon, 10 percent of one "
        "decamer per U. Magnitude and post-allocation inactivity provisional."
    )
    enzyme: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    regulatory: Stock = reads_amount(U)
    beta_subunit: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    fraction = parameter(0.1, within=(0, 1))
    # Q9NR50, NCBI Bookshelf NBK6597, catalytic gamma:epsilon
    # subcomplex. Gamma enhances exchange but has no independent
    # activity. Assume 3x free epsilon activity, with unit encounters
    # matching beta capture. Delta commitment closes this window.
    paired_fraction = parameter(0.3, within=(0, 1))
    assemble = cycle(rate=beta.reaction.association * enzyme * gamma,
                     per_cycle=[move(1, gamma, pair), spend(1, enzyme)], publish_extent=True)
    paired_reload = cycle(rate=paired_fraction * g.partition.reload_rate * pair * waiting * gtp,
                          per_cycle=[move(1, waiting, ready), move(1, gtp, gdp)], publish_extent=True)
    reload = cycle(rate=fraction * g.partition.reload_rate * enzyme * waiting * gtp,
                   per_cycle=[move(1, waiting, ready), move(1, gtp, gdp)], publish_extent=True)


epsilon = cell.stock(cytosol, "free_eif2b5", U)
gamma = cell.stock(cytosol, "free_eif2b3", U)
delta = cell.stock(cytosol, "free_eif2b4", U)
pair = cell.stock(cytosol, "eif2b_gamma_epsilon", U)
regulatory = cell.stock(cytosol, "eif2b_beta_delta", U)
parts: tuple[Component, ...] = (
    EpsilonEntry(enzyme=epsilon, gamma=gamma, delta=delta, pair=pair, complete=beta.tetramer,
                 regulatory=regulatory, beta_subunit=beta.beta,
                 waiting=g.spent, ready=g.ready, gtp=g.gtp, gdp=g.gdp),
    Access(pool=beta.beta).named("eif2b_beta_allocation"),
    Access(pool=regulatory).named("eif2b_beta_delta_access"),
    Access(pool=delta).named("eif2b4_access"),
    synthesis(delta, 0 * U / T, source="Optional delta supply alongside free gamma."),
    degradation(delta, 0.1 / T, source="Match unassembled gamma lifetime."),
    Access(pool=gamma).named("eif2b3_access"),
    synthesis(gamma, 0 * U / T, source="Conditional gamma supply."),
    degradation(gamma, 0.1 / T, source="Match free epsilon lifetime. Bound chains protected."),
    Access(pool=epsilon).named("eif2b5_access"),
    synthesis(epsilon, 0 * U / T, source="Optional precursor pulse separate from intact eIF2B supply."),
    degradation(epsilon, 0.1 / T, source="Assume 10 T lifetime before assembly."),
)
start: dict[Stock, Quantity] = {regulatory: 0 * U, epsilon: 0 * U, gamma: 0 * U, delta: 0 * U, pair: 0 * U}
