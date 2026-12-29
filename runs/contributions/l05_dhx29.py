"""Q7Z478 RHEA:13065, PMID 19109895 and PMC2799747 Fig 4.
Mammalian reconstitution and cellular polysome shifts support a
DHX29-sensitive CDC25C leader. Supply a conditional mature message.
Each scan occupies one template, a ribosome equivalent (reserved
60S), ready eIF2 and one eIF3 scaffold. Return the template on commitment. Count one
effective ATP per assisted scan as a lower-resolution assumption.
Pool eIF2 GTP hydrolysis and subunit joining at commitment, with GDP
remaining on eIF2. No inferred ATP count per nucleotide.

Use 1/T recruitment at unit partners. Assume residual 0.2/T traversal
and added 0.8/T at unit DHX29 and ATP. Direction only from experiment.
CDC25C product is a newly translated chain before activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import translation as tr
from runs.contributions.l05_eif3e import assembled
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StructuredLeader(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    eif3: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    scanning: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    loading = parameter(1 / (U * U * U * T), nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    assisted = parameter(0.8 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(message, capacity=limit * message, grant=proportional)
    exits = share(scanning, capacity=limit * scanning, grant=proportional)
    bind = cycle(rate=loading * message * free * ready * eif3,
                 per_cycle=[move(1, free, scanning), spend(1, message), spend(1, ready), spend(1, eif3)])
    pass_slow = cycle(rate=basal * scanning,
                      per_cycle=[move(1, scanning, engaged), form(1, message), form(1, eif3),
                                 form(1, spent), form(1, pi)])
    traverse = cycle(rate=assisted * enzyme * scanning * atp,
                     per_cycle=[move(1, scanning, engaged), form(1, message), form(1, eif3),
                                form(1, spent), move(1, atp, adp), form(2, pi)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_dhx29", U)
message = cell.stock(cytosol, "cdc25c_mrna", U)
inactive = cell.stock(cytosol, "inactive_cdc25c_mrna", U)
scanning = cell.stock(cytosol, "cdc25c_scanning", U)
engaged = cell.stock(cytosol, "cdc25c_ribosomes", U)
product = cell.stock(cytosol, "cdc25c_new", U)
parts: tuple[Component, ...] = (
    StructuredLeader(enzyme=active, eif3=assembled, message=message, free=tr.free, ready=ready,
                     spent=spent, scanning=scanning, engaged=engaged,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    tr.MessageDecay(message=message, inactive=inactive).named("cdc25c_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=product,
                   loading=0 / (U * T)).named("cdc25c_completion"),
    synthesis(active, 0.1 * U / T, source="Assume steady 1 U DHX29."),
    degradation(active, 0.1 / T, source="Borrow eIF5 mean lifetime of 10 T."),
    degradation(product, 0.1 / T, source="Assume 10 T turnover before activation."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, message: 0 * U, inactive: 0 * U, scanning: 0 * U,
    engaged: 0 * U, product: 0 * U,
}
