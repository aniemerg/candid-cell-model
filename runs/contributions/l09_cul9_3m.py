"""R-HSA-8956026, PMID 24793696. Retain the existing BIRC5
reaction and model its 3M inhibition. Treat the precharged package
on this branch as three Ub, retained through the existing peptide
endpoint. No topology or free Ub release inferred. Compare CPC
assembly and LL5beta access at matched active CUL9 with and without
membrane-associated 3M. Count held in both ligase totals including
the two CCDC8 phosphates and one NEDD8 on the reserved CUL9 site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_obsl1 import active as three_m, MembraneAssembly
from runs.contributions.l09_cul9 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CulNineRetention(MembraneAssembly):
    source = (
        "Assume cytosolic access to one CUL7 site in the intact "
        "CCDC8-OBSL1 complex and exclusion of both substrates during "
        "contact. Model one inhibited CUL9 site per CUL7, leaving "
        "hexamer cooperativity unresolved. Borrow 1/(U T) encounter "
        "and 0.5/T escape from membrane assembly."
    )


held = cell.stock(cytosol, "membrane_three_m_cul9_site", U)
parts: tuple[Component, ...] = (
    CulNineRetention(site=three_m, partner=active, assembled=held),
    Access(pool=active).named("active_cul9_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
