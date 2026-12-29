"""Optional CBLC recognition of an activated cellular SRC pool.

Q9ULV8, PMID 14661060 supports SRC ubiquitination by Cbl-c in
293T cells. Extrapolate to an accessible phosphotyrosine-bearing
SRC in the supplied l12_met_pxn FAK/SRC cohort. Assume a bound
or tagged unit loses access to paxillin, with both partners still
present. No inference of whole-complex degradation. Compare the
double-marked PXN pool under the same phospho-MET drive.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SrcRecognition(Recognition):
    source = (
        "Assume one pTyr-compatible unit per ligase, borrowing FEM1A "
        "1 T encounter and donor times at unit partners, 2 T escape "
        "and one precharged package covering all SRC marks."
    )


active = cell.stock(cytosol, "active_cblc", U)
bound = cell.stock(cytosol, "cblc_fak_src", U)
tagged = cell.stock(cytosol, "fak_ubiquitinated_src", U)
route = SrcRecognition(free=active, client=enzyme, complexed=bound, donor=donor, tagged=tagged)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("cblc_access"), Access(pool=bound).named("cblc_src_access"),
    Access(pool=enzyme).named("met_fak_src_access"),
    synthesis(active, 0 * U / T, source="Conditional coincident adhesion pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T free adhesion kinase residence."),
)
# Count bound in both CBLC and FAK/SRC totals, tagged only in the latter.
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U, tagged: 0 * U}
