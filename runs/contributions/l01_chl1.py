"""R-HSA-443782 and PMID 18046458. Mouse cortical work and
heterologous expression support association and enhanced NB-3
surface abundance. Model increased delivery as one possible cause.
Vary CHL1 at fixed intracellular CNTN6 and follow NOTCH1 stub supply.
Count CNTN6 in reserve, pair, free sites and receptor contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cntn6 import site
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Chl1Pair(SkaPairing):
    source = ("Assume one CHL1 per export-ready CNTN6 with 1 T unit "
              "capture and 2 T dwell like L1CAM and CNTN1.")


class ContactinExposure(Component):
    source = ("Assume 1 T combined delivery and pair separation. Retain "
              "CHL1 on the presenting membrane during this short pulse. "
              "Omit CHL1-independent delivery from the selected reserve.")
    pair: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=transit * pair, per_cycle=[move(1, pair, ligand), form(1, exposed)],
                    publish_extent=True)


free, reserve, pair, surface = (
    cell.stock(cytosol, name, U) for name in
    ("available_chl1", "export_ready_cntn6", "chl1_cntn6_pair", "surface_chl1")
)
parts: tuple[Component, ...] = (
    Chl1Pair(first=free, second=reserve, pair=pair),
    Access(pool=pair).named("chl1_cntn6_access"),
    ContactinExposure(pair=pair, ligand=site, exposed=surface),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, reserve, pair, surface)}
