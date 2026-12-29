"""PMID 29274231 resolves a human CPSF160–WDR33 scaffold and
CPSF30-dependent signal recognition. Model reversible docking of one
CPSF30 carrying a permissive FIP1 complement. PMC9512404 reports two
FIP1 binding interfaces, so leave occupancy unresolved. The docking
order is illustrative. Keep the existing assembled starting cohort.

At matched scaffold pulse compare zero and unit supplemental CPSF30
for complete CPSF and FOS processing. Count one of each partner in
recognition, complete CPSF and downstream RNA-bound complexes. No
subunit turnover over this assembly pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_cpsf6 import Access, recognition, CPSFAssembly
from cellmodel import T
from runs.nuclear_inventory import cell, nucleus


class RecognitionAssembly(CPSFAssembly):
    source = (
        "Borrow 1/(U T) docking from CPSF assembly. Assume more stable "
        "recognition than cleavage module association, 10 T residence."
    )


scaffold = cell.stock(nucleus, "cpsf160_wdr33", U)
cpsf30 = cell.stock(nucleus, "cpsf30_fip1", U)
parts: tuple[Component, ...] = (
    Access(pool=recognition).named("cpsf_recognition_access"),
    RecognitionAssembly(cleavage=scaffold, recognition=cpsf30, assembled=recognition, release=0.1 / T),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, cpsf30: 0 * U}
