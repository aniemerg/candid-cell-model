"""R-HSA-443784. Take the axon as modeled membrane and NOTCH1 as
apposed contact in this comparison. The CNTN1 site in l01_cntn1 is
opposing relative to NOTCH1, on the same side as neuronal L1CAM.
Vary L1CAM and follow NOTCH1 shedding and AP2 capture. Count the cis
pair once in both surface totals, excluding internal L1CAM.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cntn1 import site
from runs.contributions.l01_l1cam import surface
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AxonalCisPair(SkaPairing):
    source = ("Assume an isolated 1:1 contact that must separate before "
              "trans engagement or uptake. Borrow L1Anchor unit capture "
              "and 2 T residence. No inference of steric overlap.")


pair = cell.stock(cytosol, "neuronal_l1cam_cntn1_cis", U)
parts: tuple[Component, ...] = (
    AxonalCisPair(first=surface, second=site, pair=pair),
    Access(pool=site).named("axonal_cntn1_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
