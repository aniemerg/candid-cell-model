"""Q8TEL6, PMID 20551172. TRUSS recruits MYC to DDB1-CUL4.
Restrict to an optional nuclear-accessible ligase fraction and the
l09_b56a pulse with exposed MYC C terminus. The two pre-existing
phosphates identify that cohort only. No recognition requirement
for a particular phosphorylation state inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_b56a import dual, tagged, nuclear_donor
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class TrussRecognition(PerRecognition):
    source = (
        "Count one intact assembled ligase per held MYC. Borrow "
        "CRL4-COP1 capture and transfer 1/(U T) and 0.5/T escape. "
        "Assume exclusion of B56 and FBXW7 while bound, followed "
        "by the same tagged-client pool and proteasome delivery."
    )


active = cell.stock(nucleus, "available_cul4_ddb1_trpc4ap", U)
held = cell.stock(nucleus, "truss_dual_myc", U)
parts: tuple[Component, ...] = (
    TrussRecognition(ligase=active, client=dual, bound=held, package=nuclear_donor, tagged=tagged),
    Access(pool=active).named("free_truss_access"),
    Access(pool=held).named("truss_myc_access"),
    synthesis(active, 0 * U / T, source="Conditional nuclear ligase supply."),
    degradation(active, 0.1 / T, source="Borrow free FBXW7 ligase 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}
