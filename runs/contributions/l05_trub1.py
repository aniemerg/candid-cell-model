"""Q8WWH5 RHEA:56644. HeLa BID-seq and CMC validation
(doi:10.1038/s41587-022-01505-w, Supplementary Fig 7) identify
CDC6 among TRUB1 substrates. Resolve a cytosol-accessible message
fraction. Isomerization changes no nucleotide count. Assume one
effective site, no reversal and 1/T conversion at unit enzyme.

Use the reported trend toward stabilization as a hypothesis for
CDC6, with illustrative shortening 0.2/T versus basal 0.25/T.
Keep the existing miR-26 sensitivity and loading rates. Initiation
feeds the original engaged pool, so completion, product use in ORC
assembly and inactive RNA clearance still have single owners."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, share, proportional
from runs.contributions.l04_cdc6 import message, inactive, engaged
from runs.contributions.l05_ago2 import loaded
from runs.contributions.translation import free


class CDC6Isomerization(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    shortening = parameter(0.2 / T, nonnegative=True)
    repression = parameter(0.25 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    access = share(marked, capacity=limit * marked, grant=proportional)
    isomerize = flow(source=message, target=marked, rate=activity * active * message,
                     publish_total=True)
    shorten = flow(source=marked, target=inactive, rate=shortening * marked)
    silence = flow(source=marked, target=inactive, rate=repression * loaded * marked)
    recruit = flow(source=free, target=engaged, rate=loading * marked * free, publish_total=True)


active = cell.stock(cytosol, "active_trub1", U)
marked = cell.stock(cytosol, "cdc6_mrna_psi", U)
reaction = CDC6Isomerization(
    active=active,
    marked=marked,
    message=message,
    inactive=inactive,
    engaged=engaged,
    loaded=loaded,
    free=free,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U active enzyme."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 1 * U,
    marked: 0 * U,
}
