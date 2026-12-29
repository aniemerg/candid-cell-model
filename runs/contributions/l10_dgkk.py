"""Q5KSL6 RHEA:10272, optional DGKK-positive plasma membrane.

PMID 16210324, human DGKK in HEK293 cells remained surface-localized
without stimulation and showed peroxide-sensitive activity. Assume a
rapid inhibitory response to the shared cytosolic pool without assigning
a molecular sensor or consuming peroxide. Ignore recruitment and Src
signaling. DAG availability to TRPC3 competes with lipid phosphorylation.
Count one surface PA and one ADP per DGKK turnover.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import dag, pa
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KappaPhosphorylation(Component):
    source = (
        "Assume unit inhibitory midpoint and the DGKA dilute rate "
        "1/T at unit enzyme and ATP in the absence of inhibition. "
        "No conversion from exposure conditions to U. Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * substrate * atp / (1 + peroxide / (1 * U)),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "resident_surface_dgkk", U)
parts: tuple[Component, ...] = (
    KappaPhosphorylation(enzyme=active, peroxide=cytosolic, substrate=dag, product=pa,
                         atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional finite resident DGKK cohort."),
    degradation(active, 0.1 / T, source="Borrow DGKH 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
