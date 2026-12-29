"""Compare K exchange as a finite opposing Cx43 supply is shared
by homotypic and heterotypic contacts. Include local and neighboring
potassium and any pump or other membrane fluxes. Homotypic channels
cease conducting upon annular uptake. Docking and uptake are owned
by l09_annular. Recruitment tracks act upstream of surface delivery.
At matched docked channel counts, vary cytosolic calcium and follow
K exchange and Na/K pump flux. Set gate strength to zero to isolate
the effect of channel supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share, when
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_gjc2 import partner
from runs.contributions.l02_msra import repaired
from runs.contributions.l09_annular import plaque
from runs.contributions.l10_nak import potassium_in
from runs.contributions.l11_cx43_src import assembled, tethered


class PlaqueExchange(Component):
    source = (
        "R-HSA-191737 PMC2219435 rat Cx43 monovalent ion selectivity. "
        "Select a potassium component in human paired Cx43 hexamers. "
        "Borrow Cx47-Cx43 operational permeability, 1 T gradient decay "
        "at unit docked contacts, equal volumes, buffered countercharge "
        "and negligible voltage. R-HSA-190788 and PMC3361999 support "
        "separating channel assembly from CaM-dependent gating. Assume "
        "rapid closure by the local repaired CaM cohort with four "
        "Ca sites as for MYLK2. Use illustrative 1 U activation and "
        "closure scales in the dilute channel limit, ignoring sensor "
        "depletion. Share neighbor K above two pools/T. No tubulin "
        "consumption or rescaling from total hepatocyte lifetimes."
    )
    channel: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    neighbor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(neighbor, capacity=limit * neighbor, grant=proportional)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    strength = parameter(1 / U, nonnegative=True)
    _ca = calcium / (1 * U)
    _four = _ca * _ca * _ca * _ca
    # Recruited channels remain conductive until SRC completes transfer.
    _open = (channel + tethered + recruited) / (1 + strength * sensor * _four / (1 + _four))
    inward = flow(source=neighbor, target=local,
                  rate=when(neighbor > local, transfer * _open * (neighbor - local)), publish_total=True)
    outward = flow(source=local, target=neighbor,
                   rate=when(local > neighbor, transfer * _open * (local - neighbor)), publish_total=True)


parts: tuple[Component, ...] = (
    PlaqueExchange(channel=plaque, tethered=tethered, recruited=assembled, local=potassium_in, neighbor=partner,
                   calcium=calcium, sensor=repaired),
)
start: dict[Stock, Quantity] = {}
