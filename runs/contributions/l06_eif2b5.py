"""Q13144. Mammalian eIF2B epsilon can exchange nucleotide in isolation
(PMID 11323413). Assemble the gamma/delta/epsilon allotment upstream
of l05_eif2b2. This represents partner availability and does not require
a stable gamma/delta dimer. Supply this cohort in place of pre-counted
sets. Each tetramer retains one epsilon and each decamer retains two.
Only the assembled decamer uses the existing phospho-eIF2 inhibition.

Compare early eIF2 reloading before and after partner capture at equal
total epsilon. Free activity ceases when committed to assembly. The
shared decamer route resumes exchange upon completion. Each additional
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
        "decamer per U. Magnitude and intermediate inactivity provisional."
    )
    enzyme: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    fraction = parameter(0.1, within=(0, 1))
    commit = cycle(rate=beta.reaction.association * enzyme * partners,
                   per_cycle=[move(1, partners, complete), spend(1, enzyme)], publish_extent=True)
    reload = cycle(rate=fraction * g.partition.reload_rate * enzyme * waiting * gtp,
                   per_cycle=[move(1, waiting, ready), move(1, gtp, gdp)], publish_extent=True)


epsilon = cell.stock(cytosol, "free_eif2b5", U)
partners = cell.stock(cytosol, "eif2b_gamma_delta_sets", U)
parts: tuple[Component, ...] = (
    EpsilonEntry(enzyme=epsilon, partners=partners, complete=beta.partners,
                 waiting=g.spent, ready=g.ready, gtp=g.gtp, gdp=g.gdp),
    Access(pool=epsilon).named("eif2b5_access"),
    synthesis(epsilon, 0 * U / T, source="Optional precursor pulse separate from intact eIF2B supply."),
    degradation(epsilon, 0.1 / T, source="Assume 10 T lifetime before assembly."),
)
start: dict[Stock, Quantity] = {epsilon: 0 * U, partners: 0 * U}
