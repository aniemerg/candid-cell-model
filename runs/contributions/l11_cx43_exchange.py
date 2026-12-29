"""Compare K exchange as a finite opposing Cx43 supply is shared
by homotypic and heterotypic contacts. Include local and neighboring
potassium and any pump or other membrane fluxes. Homotypic channels
cease conducting upon annular uptake. Docking and uptake are owned
by l09_annular. Recruitment tracks act upstream of surface delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share, when
from runs.contributions.l01_gjc2 import partner
from runs.contributions.l09_annular import plaque
from runs.contributions.l10_nak import potassium_in


class PlaqueExchange(Component):
    source = (
        "R-HSA-191737 PMC2219435 rat Cx43 monovalent ion selectivity. "
        "Select a potassium component in human paired Cx43 hexamers. "
        "Borrow Cx47-Cx43 operational permeability, 1 T gradient decay "
        "at unit docked contacts, equal volumes, buffered countercharge "
        "and negligible voltage. Assume channel availability constant "
        "while paired. Share neighbor K above two pools/T. No tubulin "
        "consumption or rescaling from total hepatocyte lifetimes."
    )
    channel: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(neighbor, capacity=limit * neighbor, grant=proportional)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    inward = flow(source=neighbor, target=local,
                  rate=when(neighbor > local, transfer * channel * (neighbor - local)), publish_total=True)
    outward = flow(source=local, target=neighbor,
                   rate=when(local > neighbor, transfer * channel * (local - neighbor)), publish_total=True)


parts: tuple[Component, ...] = (PlaqueExchange(channel=plaque, local=potassium_in, neighbor=partner),)
start: dict[Stock, Quantity] = {}
