"""Optional glutamatergic vesicle pulse. No secretion or neuronal signaling.

Q9P2U7 rows 733378, 733395 and 884944. doi:10.1038/s41467-023-38340-9
Figs 4–5 (membrane-targeted VGLUT1 recordings and vesicle simulations)
motivate H+ exchange in addition to the packet's uniporter annotation.
Approximate glutamate loading as 1 H+ out per anion in. Keep favorable
voltage and permissive luminal chloride fixed. The separate anion channel
and K+ exchange are unresolved here. No obligatory Cl- movement assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import ProtonRecovery
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlutamateLoading(Component):
    source = (
        "Q9P2U7 GO:0098700. Small forward pulse with fixed vesicle volume. "
        "Assume linear dependence on substrate, transporter and available "
        "acid equivalents. At 1 U each, initial turnover is once per T."
    )
    transporter: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(
        rate=activity * transporter * substrate * lumen,
        per_cycle=[move(1, substrate, loaded), move(1, lumen, displaced)],
        publish_extent=True,
    )


class VesicleRecovery(ProtonRecovery):
    source = (
        "Reuse ideal brain V-ATPase 10 H+ per 3 ATP (PMC7324285) and the "
        "1 T recovery scale from l08_zinc, here for synaptic vesicles only."
    )


vesicle = cell.subject("synaptic_vesicle", "compartment")
glutamate = cell.stock(cytosol, "glutamate", U)
loaded = cell.stock(vesicle, "glutamate", U)
acid = cell.stock(vesicle, "available_protons", U)
displaced = cell.stock(cytosol, "synaptic_vesicle_displaced_protons", U)
transporter = cell.stock(vesicle, "active_vglut1", U)
pump = cell.stock(vesicle, "active_v_atpase", U)
loading = GlutamateLoading(transporter=transporter, substrate=glutamate, loaded=loaded,
                           lumen=acid, displaced=displaced)
recovery = VesicleRecovery(pump=pump, acid=acid, displaced=displaced, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    loading, recovery,
    *(part for s in (transporter, pump) for part in (
        synthesis(s, 0 * U / T, source="No sustained insertion in this optional pulse."),
        degradation(s, 0.1 / T, source="Assume 10 T mean residence, as for lysosomal pumps."),
    )),
)
# No added synaptic cohort by default. Seed e.g. 1 U each of glutamate,
# acid, transporter and pump to track loading, recovery and ATP competition.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (glutamate, loaded, acid, displaced, transporter, pump)
}
