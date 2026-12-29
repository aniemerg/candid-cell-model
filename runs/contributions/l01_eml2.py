"""PMC9530018. Human EML2-S tracks shortening tips and favors
tyrosinated microtubules. Isolate this activity from the earlier
nucleation result (PMID 11694528). Compare soluble dimer return
and VASH2 access across EML2-S inputs at matched nascent lattice.
Each occupied contact retains one alphaY-beta dimer and its tyrosine.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l12_vash2 import lattice
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TyrosinatedContact(SkaPairing):
    source = (
        "Use one EML2-S per effective terminal contact. Assume negligible "
        "binding after detyrosination and require release before either "
        "shrinkage or tail cleavage. This is a limiting protection case. "
        "Borrow 1 T unit capture and 2 T residence for reversible binding."
    )


free = cell.stock(cytosol, "free_eml2_short", U)
held = cell.stock(cytosol, "eml2_short_tyrosinated_lattice", U)
parts: tuple[Component, ...] = (TyrosinatedContact(first=free, second=lattice, pair=held),)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
