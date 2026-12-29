"""P34998. Vary CRHBP at matched CRH and UCN1 and compare
Gs turnover and UCN1 available for CRHR2. Keep one ligand in
each occupied surface site. Preserve beta-gamma and alpha
equivalents through the existing GTP exchange and reset cycle.
Consider only the initial response before CRHR1 internalization.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_crhbp import crh, ligand
from runs.contributions.l11_ucn2 import UrocortinResponse, beta2, partner, gtp, gdp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CrhResponse(UrocortinResponse):
    source = (
        "P34998 PMID 18292205, R-HSA-420173. Select CRHR1 "
        "coupling to Gs and shared adenylyl cyclase. Assume "
        "one site per receptor, matched 2 T residence and "
        "1 U apparent midpoint for CRH and UCN1 as a null "
        "comparison. Borrow CRHR2 unit Gs activation rate."
    )


surface, occupied, alternate = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_crhr1", "crh_crhr1", "ucn1_crhr1",
))
parts: tuple[Component, ...] = (
    *(CrhResponse(receptor=surface, ligand=hormone, occupied=bound, trimer=beta2.trimer,
                  alpha=beta2.active, pair=partner, donor=gtp, released=gdp).named(label)
      for label, hormone, bound in (("crh_crhr1_exchange", crh, occupied),
                                    ("ucn1_crhr1_exchange", ligand, alternate))),
    Access(pool=surface).named("crhr1_surface_access"),
    Access(pool=crh).named("outside_crh_access"),
    synthesis(surface, 0 * U / T, source="Optional CRHR1 membrane input."),
    degradation(surface, 0.1 / T, source="Borrow unoccupied CRHR2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
