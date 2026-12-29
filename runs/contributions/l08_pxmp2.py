"""Human-GEM 2.2.0 MAR03848, Q9NR77. PMID 19352492 supports a
general PXMP2 diffusion pore in mouse liver peroxisomes (~1.4 nm).
Assume human trimers pass glycine as in the reconstruction. Pore
size alone cannot establish glycine permeability or its rate.

At matched AGXT input compare cytosolic glycine available for
SHMT1 as pore density varies. The two glycine stocks change by
equal and opposite transport amounts. Net exchange vanishes at
equal amounts for the assumed equal effective volumes.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, flow, parameter, reads_amount, reads_flow,
)
from runs.contributions.l12_agxt import agxt, gly, glycine, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlycinePore(Component):
    source = (
        "Assign half the reference AGXT 0.5/T permeability to 1 U "
        "of inserted PXMP2 and half to unresolved diffusion, assuming "
        "partial redundancy. Use identical coefficients on both faces."
    )
    channel: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    remote: Stock = reads_amount(U)
    release: Flow = reads_flow(U / T)
    residual = parameter(0.25 / T, nonnegative=True)
    conductance = parameter(0.25 / (U * T), nonnegative=True)
    _rate = residual + conductance * channel
    outward = control(target=release, replace=_rate * local)
    inward = flow(source=remote, target=local, rate=_rate * remote, publish_total=True)


pore = cell.stock(peroxisome, "inserted_pxmp2_trimer", U)
route = GlycinePore(channel=pore, local=gly, remote=glycine, release=agxt.deliver)
parts: tuple[Component, ...] = (
    route,
    synthesis(pore, 0.02 * U / T, source="Balance the reference 1 U mature pore cohort."),
    degradation(pore, 0.02 / T, source="Borrow illustrative AGXT residence of 50 T."),
)
start: dict[Stock, Quantity] = {pore: 1 * U}
