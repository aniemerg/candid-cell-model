"""Q13322 and O75581. PMID 17376403 supports GRB10 competition
with Axin for the cytosolic portion of LRP6 in WNT3A signaling.
Select the shared doubly phosphorylated surface cohort because it
recruits Axin. No requirement for those marks in GRB10 binding
or specificity across Wnt ligands is inferred.

At equal WNT3A and kinase input compare Axin recruitment and its
availability for tankyrase across GRB10 supply. Bound retains one
GRB10 and one ligand-bearing receptor with both marks. Restrict
retirement to unbound GRB10 during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l06_cdk14 import double
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Grb10Capture(CapPartner):
    source = (
        "Use the cap port for one Axin-competent receptor. Assume "
        "equal encounter with Axin at 1/(U T) and 2 T residence "
        "as in the cyclin complex of l06_cdk14."
    )


free = cell.stock(cytosol, "available_grb10", U)
held = cell.stock(cytosol, "wnt_lrp6_dual_grb10", U)
parts: tuple[Component, ...] = (
    Grb10Capture(cap=double, partner=free, occupied=held, association=1 / (U * T)),
    Access(pool=double).named("lrp6_axin_site_access"),
    Access(pool=free).named("grb10_access"),
    synthesis(free, 0 * U / T, source="Optional available adaptor supply."),
    degradation(free, 0.1 / T, source="Borrow 10 T free lifetime from CDK14."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
