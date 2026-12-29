"""Optional ciliated-cell CCP2. PMID 25103237 reports mammalian
CCP2 deglutamylation and delta-2 tubulin formation. Assume human
Q5U5Z8 can also access released dimers prior to TTL capture. No
tyrosine cleavage by CCP2 here. Return delta-2 dimers to the shared
assembly supply without routing them through TTL. Compare TTL ligation
and IFT74 delivery at fixed incoming dimer pulse. One free Glu per cut,
one dimer per subsequent release, no nucleotide charge for hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_ttl import incoming
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l12_ccp1 import soluble as delta2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleTailCleavage(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    # Assume active zinc enzyme and buffered water. Match TTL capture
    # at 1 U and use TTL bypass rate for losing tail identity. Allow
    # twice the combined nominal TTL capture and escape rate for access.
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(detyr, capacity=ceiling * detyr, grant=proportional)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    trim = cycle(rate=activity * enzyme * detyr,
                 per_cycle=[move(1, detyr, product), form(1, glu)], publish_extent=True)
    deliver = flow(source=product, target=mixed, rate=release * product, publish_total=True)


active = cell.stock(cytosol, "active_agbl2", U)
parts: tuple[Component, ...] = (
    SolubleTailCleavage(enzyme=active, detyr=incoming, product=delta2, glu=glutamate, mixed=soluble),
    synthesis(active, 0 * U / T, source="Optional pulse in ciliated cells."),
    degradation(active, 0.05 / T, source="Borrow CCP1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
