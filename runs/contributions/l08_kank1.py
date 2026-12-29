"""Finite microtubule capture by KANK1-containing cortical scaffolds.

R03 CPX-26690 Description and Complex properties (ECO:0005547). All (0)
multiplicities are unresolved. Count effective tether sites, not subunits.
Bouchet et al. doi:10.7554/eLife.18124 Fig 4D,E link KANK/talin and liprin
interactions to CLASP2 recruitment in HeLa cells. Stehbens et al. PMID
24859005 link CLASPs to localized exocytosis in migrating keratinocytes.
Hypothesize that part of the generic MYO1A cohort also uses such tracks.
Arrivals near the cortex do not imply fusion. No motor chemistry resolved.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, flow, parameter,
    reads_amount, reads_flow,
)
from runs.contributions import l12_vesicles as ves
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalCapture(Component):
    source = (
        "CPX-26690. Pool talin recruitment and contact with a growing end into "
        "a first-order capture hazard under fixed background end availability. "
        "Assume 1 T to capture and 2 T residence, both shorter than mean basal "
        "vesicle localization time. A fully occupied 1 U doubles basal arrival "
        "without replacing the MYO1A contribution."
    )
    open_site: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    arrival: Flow = reads_flow(U / T)
    capture = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    guidance = parameter(0.1 / (U * T), nonnegative=True)
    attach = flow(source=open_site, target=tethered, rate=capture * open_site)
    detach = flow(source=tethered, target=open_site, rate=release * tethered)
    direct = control(target=arrival, replace=arrival.baseline + guidance * tethered * dispersed)


open_site = cell.stock(cytosol, "available_kank1_sites", U)
tethered = cell.stock(cytosol, "kank1_captured_ends", U)
capture = CorticalCapture(
    open_site=open_site, tethered=tethered, dispersed=ves.dispersed, arrival=ves.localization.localize,
)
parts: tuple[Component, ...] = (capture,)
# Fixed illustrative cohort of initially vacant cortical sites over this interval.
start: dict[Stock, Quantity] = {open_site: 1 * U, tethered: 0 * U}
