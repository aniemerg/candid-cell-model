"""Start without preformed nectin-2 tails. Follow long and short
afadin recruitment at varied opposing-site input. Count one chain
on each side for every tail including afadin- and actin-bound forms.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nectin3 import NectinContact
from runs.contributions.l06_nectin2_afadin import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinTwoContact(NectinContact):
    source = (
        "R-HSA-419011 PMIDs 9845526 and 10225955. Choose nectin-2alpha "
        "on both sides. Assume individual trans encounters with rapid "
        "lateral exchange and afadin release before separation. Borrow "
        "nectin-3 1/(U T) encounter and 2 T residence. Opposing sites "
        "are finite boundary inputs."
    )


surface = cell.stock(cytosol, "unpaired_surface_nectin2a", U)
opposed = cell.stock(cytosol, "opposed_nectin2a", U)
parts: tuple[Component, ...] = (NectinTwoContact(surface=surface, opposed=opposed, pair=tail),)
start: dict[Stock, Quantity] = {surface: 0 * U, opposed: 0 * U}
