"""Supply lateral spectrin contacts from alpha-II and beta-II chains.

Q13813. doi:10.1152/physrev.2001.81.3.1353 Fig. 2 describes
antiparallel heterodimers forming head-to-head tetramers. Select
SPTAN1 and SPTBN1 for the epithelial cortex. Resolve one accessible
ankyrin opportunity per tetramer during this window, without
requiring that both beta chains present equivalent sites.

Replace direct lateral site input with separate chain pulses.
At fixed beta-II vary alpha-II and compare E-cadherin retention.
Each free or ANK3-bound site on this route holds two of each chain.
Each intermediate holds one of each. No turnover inferred from
hepatocyte half-lives 85.983 and 80.167 h (PMID 29449567).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_ank3_spectrin import sites
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpectrinPair(TransContact):
    source = "Assume reversible 1/(U T) pairing with 2 T mean residence."


class SpectrinLattice(Component):
    source = (
        "Assume 1 T dimer depletion at unit dimer input and stable "
        "tetramers after local incorporation. Count each pair once."
    )
    dimer: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * dimer * dimer / 2,
                 per_cycle=[spend(2, dimer), form(1, site)], publish_extent=True)


alpha, beta, dimer = (cell.stock(cytosol, label, U) for label in (
    "lateral_sptan1", "lateral_sptbn1", "sptan1_sptbn1_dimer",
))
parts: tuple[Component, ...] = (
    SpectrinPair(receptor=alpha, sites=beta, occupied=dimer),
    Access(pool=dimer).named("lateral_spectrin_dimer_access"),
    SpectrinLattice(dimer=dimer, site=sites),
)
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 0 * U, dimer: 0 * U}
