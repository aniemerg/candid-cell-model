"""Q08462 RHEA:15389. PMID 8119955 supports beta-gamma
stimulation of reconstituted type II adenylyl cyclase. Model a
distinct optional cohort alongside the generic Gs effector.
Assume only Gs-driven production, with rapid additional recruitment
of accessible beta-gamma and negligible sequestration. Borrow the
ADRB1 0.5 U midpoint for both partners and 1/T hazard at unit
enzyme and saturating Gs. Assume twofold maximal potentiation and
buffer Mg. Compare PDE11A demand as Go exchange changes accessible
beta-gamma. Each ATP supplies one cyclic nucleotide and one PPi."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l06_adrb1 import beta2, partner, camp, ppi, atp_c


class TypeTwoCyclase(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    gs: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    camp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(1, nonnegative=True)
    _responsive = active * gs / (0.5 * U + gs)
    _boost = 1 + gain * partner / (0.5 * U + partner)
    produce = cycle(rate=activity * _responsive * _boost * atp,
                    per_cycle=[move(1, atp, camp), form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_surface_adcy2", U)
reaction = TypeTwoCyclase(
    active=active,
    gs=beta2.active,
    partner=partner,
    camp=camp,
    ppi=ppi,
    atp=atp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
