"""Keep one ACOT8 route for the shared ACOX1 substrate.

O14734, PMIDs 9153233 and 9299485, straight-chain ester hydrolysis.
Use the CoASH feedback model in l12_acot8 for this comparison.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l12_acot8 import active, acid, coa, reaction as split

parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
