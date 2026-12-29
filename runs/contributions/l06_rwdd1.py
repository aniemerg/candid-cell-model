"""Q9H446 and PMID 19819225, mammalian non-polysomal DRG2:DFRP2.

Resolve reversible protection of each existing DRG2 form from its
free-protein loss. Assume no change in GTP turnover or JMJD7 access
during protection. Bound proteins are stable until release. No direct
effect on ribosome occupancy or tissue-specific transcription assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_drg2 as drg
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Protection(Component):
    source = (
        "One RWDD1 per client. Assume equal binding of both forms, "
        "2 T mean residence and half-occupancy near 0.25 U free "
        "partner, matching the initial DRG2 scale. No fitted affinity."
    )
    client: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * factor * client,
                 per_cycle=[spend(1, factor), spend(1, client), form(1, protected)])
    unbind = cycle(rate=release * protected,
                   per_cycle=[spend(1, protected), form(1, factor), form(1, client)])


class PartnerAccess(Component):
    source = "Use l05_drg2 free client ceiling for competing losses and assembly."
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    factors = share(free, capacity=ceiling * free, grant=proportional)
    clients = share(modified, capacity=ceiling * modified, grant=proportional)


free = cell.stock(cytosol, "free_rwdd1", U)
native = cell.stock(cytosol, "rwdd1_drg2", U)
hydroxy = cell.stock(cytosol, "rwdd1_hydroxylated_drg2", U)
parts: tuple[Component, ...] = (
    PartnerAccess(free=free, modified=drg.hydroxy).named("rwdd1_partneraccess"),
    Protection(client=drg.native, factor=free, protected=native).named("protect_drg2"),
    Protection(client=drg.hydroxy, factor=free, protected=hydroxy).named("protect_hydroxy_drg2"),
    drg.DrgHydroxylation(active=drg.active, client=native, modified=hydroxy, donor=drg.keto,
                         oxygen=drg.oxygen, acid=drg.succinate, gas=drg.gas).named("bound_drg2_hydroxylation"),
    drg.DRG2Activity(native=native, hydroxy=hydroxy, donor=drg.gtp,
                     product=drg.gdp, pi=drg.phosphate_c).named("protected_drg2_gtpase"),
    synthesis(free, 0.0125 * U / T, source="Assume matched RWDD1 and DRG2 delivery."),
    degradation(free, 0.05 / T, source="Borrow unbound DRG2 loss rate."),
)
start: dict[Stock, Quantity] = {free: 0.25 * U, native: 0 * U, hydroxy: 0 * U}
