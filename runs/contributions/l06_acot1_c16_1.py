"""Compare PORCN acylation and C18 n-7 elongation at matched
SCD1 input. Each released C16:1 can enter free acid exchange.
Recharging costs ATP to AMP and PPi in l03_palmitoleate_return.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_palmitoleate_return import acid, donor, cyt_coa
from runs.contributions.l06_acot1 import active, OleoylHydrolysis


class PalmitoleoylHydrolysis(OleoylHydrolysis):
    source = (
        "MAR00230 Q86TX2. Transfer cytosolic ACOT1 monoene "
        "parameters 1 U and 1/T to 9Z C16:1 with water and protons "
        "buffered. Restrict to low combined C16 and C18 ester load."
    )


parts: tuple[Component, ...] = (
    PalmitoleoylHydrolysis(enzyme=active, ester=donor, acid=acid, free=cyt_coa),
)
start: dict[Stock, Quantity] = {}
