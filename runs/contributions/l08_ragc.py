"""RagB scenario aliases for one shared RagC partner and mTORC1 gate.

Q5VZM2 row 478383, PMC2475333 and PMC3867817. Interpret the l06_gator
A/B cohort as RagB. l11_rragc owns partner hydrolysis and recruitment.
Use its assumed rate of 1/(U T) and preserve permissive for l09_spg11.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l11_rragc import (
    gap as gap, gdp as permissive, gtp as loaded, loss as loss, supply as supply, switch as switch,
)

parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
