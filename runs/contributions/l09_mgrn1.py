"""An optional TSG101 cohort supports endosomal cargo delivery.

R03 O60291 IMP 53962–3 (PMID 17229889), monoubiquitination and endosome
to lysosome transport. Model nondegradative tagging of ESCRT-I component
TSG101. One donor package represents the set of modifications on one
molecule. Leave the tag in place over this pulse and count the tagged
protein as a reusable regulator rather than a proteasome substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions import l09_reformation as lys
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l11_vps25 import committed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomeDelivery(Component):
    source = (
        "PMID 26539917 supports a TSG101-dependent late fusion effect "
        "in cultured cells. Assume accessible tagged TSG101 raises a "
        "residual 0.1/T hazard by 1/T at unit regulator and ready capacity. "
        "Pool docking and fusion, one lysosomal slot per cargo patch. "
        "Only track arrival, without assigning cargo hydrolysis."
    )
    signal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    basal = parameter(0.1 / (U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    fuse = cycle(
        rate=(basal + assisted * signal) * cargo * ready,
        per_cycle=[spend(1, cargo), spend(1, ready), form(1, delivered), form(1, spent)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_mgrn1", U)
client = cell.stock(cytosol, "accessible_tsg101", U)
tagged = cell.stock(cytosol, "monoubiquitinated_tsg101", U)
delivered = cell.stock(cytosol, "lysosome_delivered_escrt_cargo", U)
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_tsg101")
delivery = EndosomeDelivery(signal=tagged, cargo=committed, ready=lys.ready,
                            spent=lys.spent, delivered=delivered)
parts: tuple[Component, ...] = (
    tagging, delivery,
    synthesis(active, 0.1 * U / T, source="Assume steady delivery at 1 U enzyme."),
    degradation(active, 0.1 / T, source="Borrow the 10 T illustrative ligase lifetime."),
)
# Add TSG101 to the VPS25 comparison. Committed plus delivered now traces
# cumulative sequestration. Other E3s share donor access with MGRN1.
start: dict[Stock, Quantity] = {active: 1 * U, client: 0 * U, tagged: 0 * U, delivered: 0 * U}


# MGRN1 (UniProt O60291) supplies the cytosol pool read by Tagging.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MGRN1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
