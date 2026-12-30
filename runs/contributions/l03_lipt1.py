"""MAR20168 names transfer to E2 but its equation releases
free lipoamide. Use PMID 29987032 human LIPT1 Q9Y234 transfer
from lipoyl GCSH to the E2 lipoyl domain. Select oxidized donor
from DLD and one vacant DLAT arm per delipoylated PDC unit.
SIRT4 acts on resting PDC so replenishing that arm restores
the unphosphorylated cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_gldc import oxidized
from runs.contributions.l03_lipt2 import apo
from runs.contributions.l05_sirt4 import inactive, pdc
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipoylTransfer(Component):
    source = (
        "Borrow LIPT2 effective transfer rate under dilute occupancy. "
        "Assume accessible arms and forward transamidation. No free "
        "lipoate, ammonia, ATP or CoA intermediate."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    unloaded: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * vacant,
                     per_cycle=[move(1, donor, unloaded), move(1, vacant, competent)],
                     publish_extent=True)


active = cell.stock(matrix, "active_lipt1", U)
parts: tuple[Component, ...] = (
    LipoylTransfer(enzyme=active, donor=oxidized, unloaded=apo, vacant=inactive, competent=pdc),
    synthesis(active, 0.05 * U / T, source="Assume balanced matrix LIPT1 import."),
    degradation(active, 0.05 / T, source="Borrow LIPT2 mean lifetime of 20 T."),
)
# At equal SIRT4 activity vary LIAS supply. Each restored PDC costs
# one lipoyl group otherwise available to GLDC and returns apo GCSH
# for LIPT2. Lipoyl-ADPR from SIRT4 remains a separate product.
start: dict[Stock, Quantity] = {active: 1 * U}


# LIPT1 (UniProt Q9Y234, RHEA:16413) supplies the matrix pool read by LipoylTransfer.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "LIPT1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
