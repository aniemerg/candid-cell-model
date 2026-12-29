"""MAR04296. In an astrocyte comparison, supply a finite prelocalized
cohort instead of the l03_etnppl matrix pulse. At equal CHKB and SGPL1
inputs track PCYT2 capture against acetaldehyde available for DERA
condensation. One C2 unit, one ammonium and one phosphate per cut.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_etnppl import EthanolamineCleavage
from runs.contributions.l06_chkb import phosphoethanolamine
from runs.contributions.l10_dera import aldehyde
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CytosolicHeadCleavage(EthanolamineCleavage):
    source = (
        "Q8TBG4 RHEA:17890. Human cortical staining in "
        "doi:10.1038/s41598-020-62145-1 supports a possible cytoplasmic "
        "fraction without resolving active localization. Use PMID "
        "22241472 apparent Km 680 µM at 1 mM/U, inherited 1/T saturated "
        "turnover, PLP-loaded sites and buffered water and protons."
    )


active = cell.stock(cytosol, "cytosolic_etnppl_sites", U)
route = CytosolicHeadCleavage(enzyme=active, head=phosphoethanolamine, aldehyde=aldehyde,
                              nitrogen=ammonium, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    degradation(active, 0.05 / T, source="Assume matrix cohort lifetime of 20 T. No second translation."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
