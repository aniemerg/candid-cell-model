"""An apposed NLGN3 site competes for delivered NRXN2-beta.

Q9NZ94. PMC2910870 Table 1, SPR ectodomains, beta-NRX2 delta4
with insert-free NL3 versus NL1 (Kd 16.48 versus 0.917 micromolar).
Borrow only this ratio for compatible splice forms. As for l02_nrxn2,
sites count accessible extracellular faces on a buffered opposing cell.
At equal NRXN2 input compare NLGN1 contacts and SorCS1 uptake with
and without NLGN3. Count each complex once in the delivered receptor
balance and once in the closed NLGN3 site balance.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact, surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuroliginContact(TransContact):
    source = (
        "Assume the NL1 residence of 2 T and put the entire SPR affinity "
        "difference into association relative to 1/(U T). Ignore avidity. "
        "l12_sorcs1 allocates unoccupied receptor across uptake and contacts."
    )


sites = cell.stock(cytosol, "apposed_nlgn3_sites", U)
bound = cell.stock(cytosol, "nrxn2_nlgn3_contacts", U)
contact = NeuroliginContact(
    receptor=surface, sites=sites, occupied=bound, association=(0.917 / 16.48) / (U * T),
)
# l02_nlgn3_dlg4 retains PSD-95 on this contact, a second consumer.
parts: tuple[Component, ...] = (contact, Access(pool=bound).named("nrxn2_nlgn3_contact_access"))
# Match the illustrative opposing NL1 site supply.
start: dict[Stock, Quantity] = {sites: 0.5 * U, bound: 0 * U}
