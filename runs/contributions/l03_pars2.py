"""Q7L3T8 RHEA:14305. Use matrix PARS2 activity for cognate
proline charging, with the shared PYCR2 product available for
PRODH oxidation. Resolve one subsequent extension on the Asn
tracer and recycle the free proline carrier.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l03_aars2 as model
from runs.contributions.l03_nars2 import product as acceptor
from runs.contributions.l03_pycr2 import proline
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProlineCharging(model.AlanineCharging):
    source = (
        "Q7L3T8. Assume dilute cognate charging at the AARS2 scale "
        "0.1/(U³ T), one AMP and PPi per transfer. No editing costs."
    )


class ProExtension(model.AlaExtension):
    source = "Borrow NARS2 elongation with implicit GTP. Ignore proline-specific pausing."


active, free, charged, product = (
    cell.stock(matrix, name, U) for name in (
        "active_pars2", "trna_pro", "pro_trna_pro", "pro_extended_peptide",
    )
)
charging = ProlineCharging(enzyme=active, amino=proline, free=free, loaded=charged,
                           atp=model.atp_m, amp=model.amp, ppi=model.ppi).named("pars2_prolinecharging")
extension = ProExtension(ribosomes=model.small, donor=charged, free=free,
                         acceptor=acceptor, product=product)
parts: tuple[Component, ...] = (
    charging, extension, Access(pool=proline).named("matrix_proline_access"),
    synthesis(active, 0.05 * U / T, source="Balance unit active PARS2 delivery."),
    degradation(active, 0.05 / T, source="Borrow EARS2 20 T mean lifetime."),
)
# At equal P5C supply compare Q reduction through PRODH. Each
# charged tRNA or extended chain removes one proline from recycling.
start: dict[Stock, Quantity] = {active: 1 * U, free: 1 * U, charged: 0 * U, product: 0 * U}


# PARS2 (UniProt Q7L3T8, RHEA:14305) supplies the matrix pool read by ProlineCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PARS2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
