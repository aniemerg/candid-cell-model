"""Optional ventricular maturation pulse above steady head replacement.

Count one head precursor with reserved light chains, one UNC45B and
one HSP90AA1 dimer per occupied complex. Existing cardiac turnover
remains the sole loss of active heads. Compare MyBP-C pair formation
and thin-unit ATP consumption across UNC45B inputs. Folding itself
charges one additional ATP per successful head.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cardiac import heads
from runs.contributions.l01_unc45a import MotorFolding
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiacFolding(MotorFolding):
    source = (
        "Q8IWX7 PMID 17369820 muscle myosin co-chaperone. PMID 23408646 "
        "human UNC45B:MYH7 structural model motivates client choice. "
        "Transfer UNC45A effective 1/(U² T) capture, 0.5/T abort, "
        "1/(U T) ATP-dependent completion. Assume rapid incorporation "
        "after folding and permissive thick filament partners."
    )


helper, client, bound = states = tuple(cell.stock(cytosol, key, U) for key in
    ("available_unc45b", "immature_myh7_head_set", "unc45b_hsp90_myh7_head_set"))
parts: tuple[Component, ...] = (
    CardiacFolding(client=client, helper=helper, dimer=empty, bound=bound, mature=heads,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0 * U / T, source="Optional striated muscle UNC45B pulse."),
    degradation(helper, 0.1 / T, source="Borrow UNC45A free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
