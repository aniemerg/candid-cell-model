"""Postmitotic RCC1 replenishes the cytosol-accessible Ran-GTP gradient.

Reactome R-HSA-9624845, PMID 10911995. Restrict exchange to the
chromatin-associated enzyme during envelope reformation. Use cytosol
for exposed chromatin before closure. Keep the nuclear XPOT stock
distinct. Local enrichment is implicit, with no predicted spatial field.
Compare precursor recruitment and Y-complex release from equal Ran-GDP
and GTP pulses at different active RCC1. Each exchange returns one
free GDP and retains one guanine nucleotide on the same Ran.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_ran_fusion import ran
from runs.contributions.l08_ran_nup import gtp as loaded
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChromatinRanExchange(Component):
    source = (
        "Assume net forward exchange at high free GTP relative to GDP "
        "during the pulse. Match l08_bloc3 exchange scale of 1 T at "
        "unit enzyme and GTP. Hydrolysis belongs to RanGAP-dependent routes."
    )
    enzyme: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * enzyme * inactive * donor,
                     per_cycle=[move(1, inactive, active), move(1, donor, released)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "exposed_chromatin_rcc1", U)
route = ChromatinRanExchange(enzyme=enzyme, inactive=ran, active=loaded, donor=gtp, released=gdp)
supply = synthesis(enzyme, 0 * U / T, source="No ongoing postmitotic recruitment by default.")
loss = degradation(enzyme, 0.1 / T, source="Assume 10 T effective residence on exposed chromatin.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
