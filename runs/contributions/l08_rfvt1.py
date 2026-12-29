"""R-HSA-3165230, remaining catalyst. Basolateral RFVT1 (SLC52A1, Q9NWF4).

RFVT2 is in l08_riboflavin and apical RFVT3 in l08_rfvt3. PMID
20463145 (transfected HEK293, hRFT-1 is RFVT1): riboflavin Km about
1.38 micromolar, uptake independent of Na+, Cl- and of pH from 5.4
to 8.4, highest message in placenta and small intestine. PMID
21854757 (Caco-2 and MDCK): hRFT-1 is mainly basolateral, where the
RFVT3 of this cell's naming is apical.

The serosal side gets its own bath, apart from the lumenal
riboflavin_outside. RFVT1 equilibrates cytosolic riboflavin with it
on one carrier in either direction, no ion moved. With the l08_rfvt3
intestinal cohort the cytosolic pool rises and RFVT1 passes vitamin
on to the serosal side, in competition with RFK trapping as FMN,
ABCG2 secretion and mitochondrial entry. With vitamin supplied
serosally it runs inward, the placental direction, and feeds RFK.
Compare FMN and serosal riboflavin at equal lumenal pulse across
RFVT1 supply.

Measured: Km, used at the 1 micromolar per U mapping of
l08_riboflavin. Only uptake was measured, so the symmetric reverse
leg is assumed, as that module assumed for RFVT2. Implemented
without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_riboflavin import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasolateralRiboflavin(Component):
    source = (
        "Q9NWF4. Km 1.38 U from PMID 20463145. Borrowed: 1 U/T "
        "maximum per U carrier and symmetric competing faces from "
        "the RFVT2 law. No Vmax is converted. The cytosolic "
        "riboflavin policy stays in l08_riboflavin."
    )
    carrier: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    serosal: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(1.38 * U, within=(0.001, 1000))
    # km stays positive, so the divisor is never zero.
    _exchange = maximum * carrier / (km + cytosolic + serosal)
    release = flow(source=cytosolic, target=serosal, rate=_exchange * cytosolic,
                   publish_total=True)
    uptake = flow(source=serosal, target=cytosolic, rate=_exchange * serosal,
                  publish_total=True)


carrier = cell.stock(cytosol, "basolateral_rfvt1", U)
# Finite serosal bath indexed against the cell, as riboflavin_outside is.
serosal = cell.stock(cytosol, "riboflavin_serosal", U)
parts: tuple[Component, ...] = (
    BasolateralRiboflavin(carrier=carrier, cytosolic=inside, serosal=serosal).named(
        "l08b_rfvt1_basolateral_exchange"),
    synthesis(carrier, 0 * U / T, source="Optional basolateral cohort, no message modeled."),
    degradation(carrier, 0.1 / T, source="Borrow the RFVT2 synthetic 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, serosal: 0 * U}
