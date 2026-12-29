"""Couple a finite lactate bath to Gi2 nucleotide exchange.

Q9BXC0 GO:0007193. PMID 19047060 found lactate responses over 1-20 mM
in adipocyte studies and receptor internalization after activation.
Resolve the early surface window before trafficking. Assume Gi2 can
serve this Gi-coupled receptor. No exclusive isoform assignment or
conversion of bath amounts to measured response concentrations.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l08_gnai2 import active, resting
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_mct1 import outside
from runs.contributions.l11_gpr171 import BigLenResponse
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LactateResponse(BigLenResponse):
    source = (
        "Use the existing ligand binding and Gi2 exchange scheme. The "
        "inherited peptide port carries extracellular lactate here. Borrow "
        "1 T unit encounter times and 2 T residence for a short pulse. "
        "GTP replaces bound GDP, retaining the existing Gi2 hydrolysis route."
    )


class BathAccess(Component):
    source = "Assume MCT1 and HCAR1 share up to three bath pools per T."
    ligand: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)


free = cell.stock(cytosol, "surface_hcar1", U)
bound = cell.stock(cytosol, "lactate_hcar1", U)
response = LactateResponse(peptide=outside, free=free, bound=bound,
                           ready=resting, active=active, gtp=gtp, gdp=gdp)
parts: tuple[Component, ...] = (BathAccess(ligand=outside), response)
# Supply a stable surface cohort with Gi2 and count bound ligand alongside bath and cytosol.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
