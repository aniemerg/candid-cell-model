"""An optional capped subset of newly membrane-docked mother sites.

Reactome R-HSA-5626227, PMID 24982133 (CEP164 recruitment of TTBK2).
PMID 30375385 Fig 5 reports MPP9 phosphorylation at two serines by
TTBK2 and links MPP9 loss to CP110-CEP97 displacement. Resolve a
two-transfer branch without asserting both are obligatory. Assume one
latent CEP290 site becomes available to NPHP5 on uncapping. This
timing hypothesis does not require direct competition for a binding site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_cep83 import docked
from runs.contributions.l11_nphp5 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CapClearance(Component):
    source = (
        "Capped inputs are CP110:CEP97:MPP9 with latent CEP290. Assume "
        "rapid TTBK2 localization with a half-effect at 1 U docked sites. "
        "Docking is permissive and retained. Match shared ALK2 two-transfer "
        "completion scale at unit ATP and active kinase. Pool MPP9 removal "
        "over 1 T, collecting phosphorylated fragments and released cap "
        "partners without resolving protein disposal."
    )
    dock: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    cp110: Stock = reads_amount(U)
    cep97: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    removal = parameter(1 / T, nonnegative=True)
    modify = cycle(rate=activity * kinase * capped * atp * dock / (dock + 1 * U),
                   per_cycle=[move(1, capped, marked), move(2, atp, adp)])
    uncap = cycle(rate=removal * marked, publish_extent=True,
                  per_cycle=[move(1, marked, available), form(1, fragments),
                             form(1, cp110), form(1, cep97)])


kinase, capped, marked, fragments, cp110, cep97 = (
    cell.stock(cytosol, name, U) for name in (
        "active_ttbk2", "cep290_mpp9_cp110_cep97", "cep290_bisphospho_mpp9_cp110_cep97",
        "bisphospho_mpp9_fragments", "free_cp110", "free_cep97",
    )
)
route = CapClearance(dock=docked, kinase=kinase, capped=capped, marked=marked,
                     available=sites, fragments=fragments, cp110=cp110, cep97=cep97,
                     atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0.05 * U / T, source="Assume effective supply maintaining 1 U."),
    degradation(kinase, 0.05 / T, source="Assume slow 20 T turnover during docking."),
)
# Supply capped sites separately from already available CEP290. Compare
# NPHP5 binding and BBS2 entry. Each uncapping frees both partners once.
start: dict[Stock, Quantity] = {
    kinase: 1 * U, capped: 0 * U, marked: 0 * U, fragments: 0 * U, cp110: 0 * U, cep97: 0 * U,
}
