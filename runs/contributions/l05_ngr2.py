"""Q86UN3. PMID 15673660 supports neuronal NgR2 recognition
of MAG with sialic acid dependence. Assume a competent sialylated
GPI-linked neuronal cohort. No cytosolic catalytic domain.
Select the binding-only limit without additional transducers.
This leaves direct NgR2 signaling unresolved.

Compare existing GT1b-dependent RhoA loading at fixed glial
MAG input as NgR2 surface delivery varies. One MAG binding
opportunity retains either one receptor or one ganglioside.
Count each NgR2 complex in both totals. No GT1b loss on release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mag import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NgrContact(SkaPairing):
    source = (
        "Assume independent, mutually exclusive MAG contacts "
        "on the l12_mag 1/(U T) encounter and 2 T residence "
        "scales. No inference of relative avidity."
    )


surface = cell.stock(cytosol, "axonal_gpi_ngr2", U)
held = cell.stock(cytosol, "axonal_ngr2_mag_contact", U)
parts: tuple[Component, ...] = (
    NgrContact(first=surface, second=sites, pair=held),
    Access(pool=sites).named("external_mag_sites_access"),
    Access(pool=surface).named("ngr2_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional arrival of mature GPI-anchored NgR2."),
    degradation(surface, 0.05 / T, source="Assume free residence ten times MAG binding lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, held: 0 * U}
