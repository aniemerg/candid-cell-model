"""O95847 RHEA:34979. PMIDs 22524567 and 26182433 support
proton transport by reconstituted neuronal UCP4. Test inward
return under positive respiratory drive. Use the existing drive
unit as one transmembrane H equivalent, with buffered bulk pH.
No ATP production or independent chloride transport in this limb.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, parameter, reads_amount, spend
from runs.contributions.l01_lipe import oleate
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FattyAcidDependentReturn(Component):
    source = (
        "Assume rapid partition from free cytosolic oleate into "
        "the membrane and IMS ATP equilibration with cytosol. "
        "Treat both ligands as reversible nondepleting modulators. "
        "Use illustrative 1 U midpoints for both and a 0.1/T "
        "maximum fractional leak at unit active carrier."
    )
    carrier: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    purine: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    inward = cycle(
        rate=activity * carrier * drive * acid / (1 * U + acid) * (1 * U) / (1 * U + purine),
        per_cycle=[spend(1, drive)], publish_extent=True,
    )


active = cell.stock(matrix, "inserted_ucp4", U)
route = FattyAcidDependentReturn(carrier=active, acid=oleate, purine=atp_c, drive=gradient)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional inserted neuronal carrier cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC25A26 lifetime of 20 T."),
)
# Compare complex V activity at matched respiratory input and
# oleate. Eight inward equivalents equal the drive budget for
# one modeled synthase rotation without fixing the ATP change.
start: dict[Stock, Quantity] = {active: 0 * U}
