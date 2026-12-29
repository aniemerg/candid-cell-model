"""MAR06774 RHEA:15450 is the ordered HGD reaction in l10_hgd."""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l10_hgd import active, reaction

parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
