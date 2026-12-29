"""R-HSA-6786048. Human HNK-1ST on NCAM1 (PMIDs 9478973, 10464296).

Select one accessible terminal reporter per NCAM1 in the neural
B4GALT2/B3GAT1 pulse. Follow the terminal glucuronate 3-O-sulfate
to surface display. Allow exit before modification at the same
rate. Track the two surface cohorts separately without assigning
either an agrin affinity or creating another NCAM1 per terminal site.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_b4galt2 import product
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HNK1Access(Component):
    source = "Share two cohorts per T between export and final sulfation as for G0."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


class HNK1ST(Sulfation):
    source = "Assume GAL3ST1 low-load 1/T hazard at unit enzyme and PAPS. No measured CHST10 kinetics."


active = golgi_stock("active_chst10")
sulfated = golgi_stock("ncam1_hnk1")
display = cell.stock(cytosol, "surface_ncam1_hnk1", U)
plain = cell.stock(cytosol, "surface_ncam1_unsulfated_hnk1", U)
parts: tuple[Component, ...] = (
    HNK1Access(available=product),
    HNK1ST(active=active, donor=paps, spent=pap, acceptor=product, product=sulfated),
    SurfaceDelivery(arrived=sulfated, exposed=display).named("ncam1_hnk1_delivery"),
    SurfaceDelivery(arrived=product, exposed=plain).named("ncam1_unsulfated_delivery"),
    synthesis(active, 0 * U / T, source="Optional neural enzyme pulse as for B3GAT1."),
    degradation(active, 0.05 / T, source="Borrow 20 T B3GAT1 lifetime."),
)
# Vary PAPS at fixed neural enzyme pulses. Count one PAPS spent per
# sulfated plus displayed HNK-1, and compare GAL3ST1 transfer.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, sulfated, display, plain)}
