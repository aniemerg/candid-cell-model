"""Secretory glycopeptide tracer with a single accessible terminal GlcNAc.

P15291 rows 178271-2 IDA. PMID 821753 human milk galactosyltransferase
acceptor studies motivate explicit GlcNAc availability. Use the shared
Golgi B4GALT1 enzyme, donor allocation and one UDP release per transfer.
This pulse is distinct from the repeat-growing B3GNT2 cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l12_lactose import GalTransfer, free, gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycopeptideExit(Component):
    source = (
        "Model a finite Golgi processing window. Use l11_copii estimated "
        "0.5/T departure for both forms so enrichment reflects processing "
        "alone. No mandatory glycan checkpoint. At 1 U enzyme and donor "
        "the transfer hazard is twice exit. Allow both requests under "
        "a 2/T access ceiling. Mature means LacNAc-positive here only."
    )
    substrate: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    bypass = flow(source=substrate, target=early, rate=dispatch * substrate)
    secrete = flow(source=processed, target=mature, rate=dispatch * processed, publish_total=True)


substrate = golgi_stock("secretory_glycopeptide_glcnac")
processed = golgi_stock("secretory_glycopeptide_lacnac")
early = cell.stock(cytosol, "secreted_glycopeptide_glcnac", U)
mature = cell.stock(cytosol, "secreted_glycopeptide_lacnac", U)
addition = GalTransfer(
    active=free, donor=gal, acceptor=substrate, product=processed, released=udp,
).named("secretory_b4galt1")
delivery = GlycopeptideExit(substrate=substrate, processed=processed, early=early, mature=mature)
parts: tuple[Component, ...] = (addition, delivery)
# The four states conserve the input pulse. Processed + mature equals transfer extent.
start: dict[Stock, Quantity] = {s: 0 * U for s in (substrate, processed, early, mature)}
