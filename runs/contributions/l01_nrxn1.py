"""PMID 20064387 mammalian neuronal binding studies. Supply opposing
LRRTM2 sites only for a presynaptic NRXN1-beta cohort lacking the SS4
insert. Compare NLGN1 occupancy and CASK access at equal NRXN1.
Count both contacts in site and receptor balances. Only the marked
contact carries a phosphate. Leave downstream synapse formation open.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_cask import TransContact, free, marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LrrtmContact(TransContact):
    source = (
        "Assume one mutually exclusive trans contact per neurexin. "
        "Borrow NLGN1 1 T encounter at unit partners and 2 T residence "
        "for both tail states. No relative affinity inferred."
    )


sites = cell.stock(cytosol, "opposing_lrrtm2_sites", U)
contact = cell.stock(cytosol, "nrxn1_beta_lrrtm2_trans", U)
phospho = cell.stock(cytosol, "nrxn1_beta_phospho_lrrtm2_trans", U)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("lrrtm2_site_access"),
    LrrtmContact(receptor=free, sites=sites, occupied=contact).named("nrxn1_lrrtm2"),
    LrrtmContact(receptor=marked, sites=sites, occupied=phospho).named("phospho_nrxn1_lrrtm2"),
    # Owner policy: contact release here and PSD-95 retention (l06_lrrtm2_dlg4) both take engaged contacts.
    Access(pool=contact).named("nrxn1_lrrtm2_contact_access"),
    Access(pool=phospho).named("phospho_nrxn1_lrrtm2_contact_access"),
)
start: dict[Stock, Quantity] = {sites: 0 * U, contact: 0 * U, phospho: 0 * U}
