"""PMID 23248271 and PDB 5V5V. GPI-anchored MDGA1 masks a
neurexin contact on NLGN2 in cis. Two MDGA1 Ig1-Ig2 fragments
span a neuroligin dimer. Count two equivalent overlapping trans
binding opportunities per dimer, neglect cooperativity. Track
both postsynaptic proteins as finite opposing boundary inputs
to the modeled cell's NRXN1β, like l02_nrxn1_dag1.

Vary opposing MDGA1 with calcium permissive and equal compatible
NRXN1β and NLGN2 sites. Compare free receptors for CASK and
trans engagement. Two times dimers equals free sites plus masked
plus both trans states. Count one MDGA1 per masked site, one
NRXN1 per trans state and a phosphate only in marked contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_cask import TransContact, free, marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuroliginTwoContact(TransContact):
    source = (
        "Assume NLGN1 encounter scale and 2 T residence for all "
        "three contacts. Nanomolar soluble-domain affinity does "
        "not set two-dimensional cis versus trans encounter rates."
    )


sites, mdga, masked, contact, phospho = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "opposing_nlgn2_sites", "opposing_gpi_mdga1", "opposing_nlgn2_mdga1_cis",
        "nrxn1_beta_nlgn2_trans", "nrxn1_beta_phospho_nlgn2_trans",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("nlgn2_site_access"),
    *(NeuroliginTwoContact(receptor=r, sites=sites, occupied=s).named("nlgn2_" + name)
      for r, s, name in ((mdga, masked, "mask"), (free, contact, "nrxn1"), (marked, phospho, "phospho_nrxn1"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
