"""Q96I59 RHEA:11180 PMID 25385316. Human mitochondrial NARS2
directly activates asparagine. No glutamine amidotransferase step.
Select an already imported amino acid cohort without assuming free
equilibration with cytosolic NARS1. Reuse tRNA after each extension.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.bridge_supply import assemble_supply
from runs.contributions import l03_aars2 as model
from runs.contributions.l03_hars2 import product as acceptor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AsparagineCharging(model.AlanineCharging):
    source = (
        "Q96I59. Borrow AARS2 dilute 0.1/(U³ T) charging law with "
        "Mg in excess. Pool activation and transfer. One AMP and "
        "diphosphate released per new Asn-tRNA."
    )


class AsnExtension(model.AlaExtension):
    source = "Borrow matrix HARS2 tracer extension with permissive elongation energy."


active, amino, free, charged, product = (
    cell.stock(matrix, name, U) for name in (
        "active_nars2", "asparagine", "trna_asn", "asn_trna_asn", "asn_extended_peptide",
    )
)
charging = AsparagineCharging(enzyme=active, amino=amino, free=free, loaded=charged,
                              atp=model.atp_m, amp=model.amp, ppi=model.ppi)
extension = AsnExtension(ribosomes=model.small, donor=charged, free=free,
                         acceptor=acceptor, product=product)
# PMID 29449567 Data 2 row 2907 nondividing human hepatocytes,
# mean of 127.725 and 142.639 h at local AARS2 mapping 10 min/T.
loss = 0.693147 / (135.182 * 6 * T)
parts: tuple[Component, ...] = (
    charging, extension,
    synthesis(active, loss * (1 * U), source="Assume balance at unit mature NARS2."),
    degradation(active, loss, source="Human hepatocyte turnover proxy above."),
)
# At fixed Asn count vary tRNA abundance. Before HARS2 delivery,
# each charged carrier sequesters one Asn and contributes PPi to PPA2.
start: dict[Stock, Quantity] = {
    active: 1 * U, amino: 0 * U, free: 1 * U, charged: 0 * U, product: 0 * U,
}


# Human NARS2, UniProtKB 2026_04 Q96I59. Use shared matrix delivery for a reviewed human
# transit-peptide annotation. TOM, TIM23-PAM and MPP passage are assumed.
# UniProtKB Q96I59, RHEA:11180, reviewed subunit annotation, PMID 25807530, PMID 35558980.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
nars2_assembly, expression_birth = assemble_supply(
    parts, "NARS2", active, matrix, ((1, 1, 2),),
    route="matrix", existing_message=True, shared=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="NARS2 precursor loss is illustrative. UniProtKB Q96I59 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
