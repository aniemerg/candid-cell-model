"""P29122. Account for the ER processing delay before PCSK6 secretion.

PMIDs 8615794, 9738469 and 9032441. Select a monomeric PACE4A-I
pulse with predominantly intramolecular processing before ER exit.
Borrow the slow cleavage relative to secretion from primary anterior
pituitary cells for the cardiac corin comparison. Resolve propeptide
equivalents at cleavage without assigning dissociation timing. Assume
active pericellular enzyme after Golgi transit.

With direct PCSK6 arrival off, vary ER precursor at equal procorin
and compare COPII availability, surface corin and ANP. All export
states plus free, corin-bound and retired enzyme count one chain
each. One coat slot only while loaded. Buffer hydrolytic water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_pcsk6 import enzyme
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis
from runs.contributions.l02_rcn3 import arrived as golgi
from runs.contributions.l02_rcn3 import loaded
from runs.contributions.l02_rcn3 import outbound as transit
from runs.contributions.l02_rcn3 import precursor


class PaceProcessing(Component):
    source = "Assume mean 8 T autocleavage versus 2 T post-Golgi release. No absolute time mapping."
    precursor: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    processing = parameter(0.125 / T, nonnegative=True)
    mature = cycle(rate=processing * precursor,
                   per_cycle=[move(1, precursor, ready), form(1, fragments)], publish_extent=True)


ready, fragments = states = tuple(cell.stock(cytosol, name, U) for name in ("er_processed_pace4", "pace4_propeptide_equivalents"))
parts: tuple[Component, ...] = (
    synthesis(precursor, 0 * U/T, source="Optional ER proPACE4 input after signal peptide processing."),
    PaceProcessing(precursor=precursor, ready=ready, fragments=fragments),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=transit, arrived=golgi).named("pace4_exit"),
    SurfaceDelivery(arrived=golgi, exposed=enzyme).named("pace4_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
