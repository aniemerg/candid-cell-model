"""PMID 27224062 reports SDCCAG8-dependent centrosomal localization
of RABEP2 and association in human cells. Represent capture as a
localization event without assigning a direct interaction. No
specific ciliary cargo or assembly step is established by this result.

Use a conditional ciliated endothelial scenario combining that result
with the Rab4A route of PMID 29425100. Assume rapid exchange of free
endosomal effector with the cytoplasmic pool. At fixed RABEP2 vary
SDCCAG8 sites and compare Rab4A pairing and receptor return. Each
retained unit counts one accessible site and one RABEP2, unavailable
to Rab4A until release. Whole hepatocyte counts do not fix this pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rabep2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CentrosomalRetention(BAF45Binding):
    source = (
        "Assume one effective RABEP2 site per SDCCAG8 unit. Borrow "
        "centriolar satellite capture 1/(U T) and release 0.5/T."
    )


sites = cell.stock(cytosol, "centrosomal_sdccag8_sites", U)
held = cell.stock(cytosol, "centrosomal_sdccag8_rabep2", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("rabep2_partition"),
    # The site pool gained a second consumer: l02b_sdccag8_cep131 binds
    # CEP131 to the same sites (PMID 27224062 reports both partners).
    # The finite proportional ceiling is declared once, here in the
    # owner's file, so RABEP2 and CEP131 share the sites instead of
    # drawing on them independently.
    Access(pool=sites).named("l12_sdccag8_site_access"),
    CentrosomalRetention(scaffold=sites, partner=free, assembled=held),
)
start: dict[Stock, Quantity] = {sites: 0 * U, held: 0 * U}
