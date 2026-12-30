"""Cytosol-facing ER phospholipid precursor supply.

R03 O95470 GO:0008117, IDA 88727 and 88729. For the saturated C18
substrate the other product is hexadecanal (doi:10.1111/bph.70234,
EC 4.1.2.27). PMID 28521611 motivates routing the released head group
toward PE from neuronal sphingolipid studies. End at CDP-ethanolamine,
leaving phospholipid incorporation and membrane distribution unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_chkb import phosphoethanolamine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.nucleotide_pools import ctp
from runs.protein_turnover import degradation, synthesis


class EthanolamineSupply(Component):
    source = (
        "Reactome R-HSA-1498781, R-HSA-1483213. Assume rapid access of "
        "PCYT2 to the existing CHKB product. Use PLP-loaded SGPL1 and "
        "active PCYT2 amounts with unit-input turnover of 1/T at both "
        "steps, chosen to expose donor depletion during a short pulse."
    )
    lyase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    cdp_ethanolamine: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    split = cycle(
        rate=cleavage * lyase * substrate,
        per_cycle=[spend(1, substrate), form(1, aldehyde), form(1, head)],
        publish_extent=True,
    )
    activate = cycle(
        rate=activation * transferase * head * ctp,
        per_cycle=[spend(1, head), spend(1, ctp), form(1, cdp_ethanolamine), form(1, ppi)],
        publish_extent=True,
    )


sgpl1 = cell.stock(cytosol, "er_sgpl1_plp", U)
pcyt2 = cell.stock(cytosol, "er_active_pcyt2", U)
substrate = cell.stock(cytosol, "sphinganine_1_phosphate", U)
aldehyde = cell.stock(cytosol, "hexadecanal", U)
cdp_ethanolamine = cell.stock(cytosol, "cdp_ethanolamine", U)
supply = EthanolamineSupply(
    lyase=sgpl1, transferase=pcyt2, substrate=substrate, aldehyde=aldehyde,
    head=phosphoethanolamine, ctp=ctp, cdp_ethanolamine=cdp_ethanolamine, ppi=ppi,
)
# Cleavage here is no longer the only draw on the cytosolic saturated
# phosphate: l08b_mfsd2b_sphingoid_export takes it out of the cell on
# SPNS2 and MFSD2B. One policy belongs with the declaration, so the
# shared l09_turnover ceiling is added here rather than in that file.
parts: tuple[Component, ...] = (
    supply, Access(pool=substrate).named("cytosolic_sphinganine_1_phosphate_access"),
) + tuple(
    rule for enzyme in (sgpl1, pcyt2) for rule in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced ER delivery at unit enzyme."),
        degradation(enzyme, 0.05 / T, source="Assume enzyme lifetime of 20 T."),
    )
)
# No added sphingoid pulse. One CTP unit can activate one head group.
start: dict[Stock, Quantity] = {
    sgpl1: 1 * U, pcyt2: 1 * U, substrate: 0 * U, aldehyde: 0 * U,
    ctp: 1 * U, cdp_ethanolamine: 0 * U,
}
