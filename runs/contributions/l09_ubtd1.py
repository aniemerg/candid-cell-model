"""Q9HAC8. PMID 25382750 human cell evidence for UBTD1-promoted
MDM2 turnover. Select the optional mobile fraction, so commitment
competes with return to nuclear p53 and CDH1 docking. Keep existing
MDM2 production unchanged. No feedback onto UBTD1 expression inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_mdm2_cdh1 import mobile
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MdmCommitment(Tagging):
    source = (
        "Use one UBTD1-associated transfer-competent unit, absorbing "
        "the unresolved ligase partner without assigning intrinsic "
        "catalysis to UBTD1. Borrow SPOP 1/(U² T) rate and one "
        "precharged package per mobile MDM2. Count the package in "
        "tagged, occupied and terminal equivalents."
    )


active, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "ubtd1_transfer_units", "ubtd1_tagged_mdm2", "proteasome_mdm2", "mdm2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    MdmCommitment(ligase=active, donor=donor, client=mobile, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_mdm2"),
    Process(bound=busy, free=free, products=products).named("process_mdm2"),
    synthesis(active, 0 * U / T, source="Optional UBTD1-associated machinery pulse."),
    degradation(active, 0.1 / T, source="Borrow SPOP 10 T competent lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tagged, busy, products)}
