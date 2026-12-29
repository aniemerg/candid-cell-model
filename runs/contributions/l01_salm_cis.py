"""R-HSA-8849900. Reversible lateral pairs before scaffold recruitment.

PMID 18227064 reports strong brain co-immunoprecipitation among
SALMs 1–3. Approximate the heteromers by one copy of each partner
in the same membrane. Use a limiting scenario where pairs remain
outside PSD95 clusters until separation. This is a spatial assumption
and does not assign a direct PDZ competition or a trans interaction.

At fixed SALM1 and SALM2 vary SALM3. Compare SALM1-GluN1 contacts,
SALM2-AMPA retention and RTN3C occupancy. Count each pair toward both
participating receptor totals without making additional surface input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l12_salm_dlg4 import one, two, three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LateralPair(TransContact):
    source = (
        "Borrow SALM4 cis capture 1/(U T) and 2 T residence "
        "for all heteromers. No ranking from co-precipitation."
    )


pair12, pair13, pair23 = states = tuple(cell.stock(cytosol, name, U) for name in (
    "salm1_salm2_cis", "salm1_salm3_cis", "salm2_salm3_cis",
))
parts: tuple[Component, ...] = (
    LateralPair(receptor=one, sites=two, occupied=pair12).named("salm1_salm2_lateral"),
    LateralPair(receptor=one, sites=three, occupied=pair13).named("salm1_salm3_lateral"),
    LateralPair(receptor=two, sites=three, occupied=pair23).named("salm2_salm3_lateral"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
