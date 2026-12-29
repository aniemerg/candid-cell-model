"""Vary TRIT1 at fixed dimethylallyl donor. Compare initial carrier
delivery to SARS1 and PPi release. Count modified and unmodified exits
separately without inferring a charging requirement for this mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_psph import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerModification(Component):
    source = (
        "Reactome 99 R-HSA-6784462, Q9H3H1 PMID 24126054: restrict the "
        "additional pulse to eligible cytosolic serine tRNAs. Keep "
        "dimethylallyl diphosphate separate from its IPP isomer. "
        "Assume one modification per carrier competing with direct "
        "handoff at 1/T at unit inputs, 2/T combined access. Mature "
        "carriers enter the same free pool, with no inferred change in "
        "aminoacylation kinetics or general effect on all tRNAs."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=transfer * substrate * enzyme * donor,
                   per_cycle=[move(1, substrate, product), spend(1, donor), form(1, released)],
                   publish_extent=True)
    bypass = flow(source=substrate, target=product, rate=transit * substrate, publish_total=True)


active = cell.stock(cytosol, "active_trit1", U)
donor = cell.stock(cytosol, "dimethylallyl_diphosphate", U)
precursor = cell.stock(cytosol, "trit1_eligible_trna_ser", U)
processing = SerModification(enzyme=active, substrate=precursor, donor=donor, product=free, released=ppi)
supply = synthesis(active, 0.1 * U / T, source="Assume 1 U active steady supply.")
loss = degradation(active, 0.1 / T, source="Borrow SARS1 lifetime of 10 T.")
parts: tuple[Component, ...] = (processing, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 0 * U, donor: 0 * U}
