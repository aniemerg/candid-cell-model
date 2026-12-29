"""Q8TDI7. PMID 23871232 mouse hair-cell recordings support
TMC2-containing mechanotransduction channels and Ca permeability.
Borrow this mode for a vestibular hair-cell pulse. Treat the supplied
fraction as mechanically opened with a fixed inward drive, without
inferring voltage gating from a family annotation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BundleCurrent(Component):
    source = (
        "Use the existing external aliquots as an apical K-rich, Ca-poor "
        "bath for this short pulse. Treat accessory proteins as permissive. "
        "Borrow TRPV1 1/T entry at unit open amount for Ca and assume "
        "the same effective rate for K to isolate bath availability. "
        "No fixed coupling ratio, electrical feedback or Na flux modeled."
    )
    opened: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    ca_out: Stock = reads_amount(U)
    ca_in: Stock = reads_amount(U)
    potassium_rate = parameter(1 / (U * T), nonnegative=True)
    calcium_rate = parameter(1 / (U * T), nonnegative=True)
    potassium = flow(source=k_out, target=k_in, rate=potassium_rate * opened * k_out, publish_total=True)
    calcium = flow(source=ca_out, target=ca_in, rate=calcium_rate * opened * ca_out, publish_total=True)


opened = cell.stock(cytosol, "open_bundle_tmc2_channels", U)
reaction = BundleCurrent(opened=opened, k_out=potassium_out, k_in=potassium_in,
                         ca_out=bath, ca_in=calcium)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(opened, 0 * U / T, source="Finite mechanical opening pulse only."),
    degradation(opened, 1 / T, source="Assume 1 T loss of open state through closure."),
)
# Count each ion across both sides. PMCA sees the added cytosolic Ca.
start: dict[Stock, Quantity] = {opened: 0 * U}
