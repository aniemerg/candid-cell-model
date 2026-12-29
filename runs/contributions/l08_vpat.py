"""An optional polyamine vesicle pulse fed by l11_putrescine production.

Q6NT16 rows 486360 and 486363 (IDA). Hiasa et al., PMC4213795 Fig 1g–i,
report apparent Km 4.2 mM for spermidine in reconstituted proteoliposomes.
Assume 1 U accessible cytosolic spermidine corresponds to 1 mM for this
occupancy term alone. Assume three H+ out per spermidine in for charge
balance, since the gradient dependence does not fix the stoichiometry.
Keep this vesicle cohort separate from VGLUT1 and lysosomes.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_vglut1 import VesicleRecovery
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_putrescine import spermidine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PolyamineStorage(Component):
    source = (
        "Q6NT16 GO:0015312. Assume a short forward pulse with a linear "
        "acid availability factor at low drive. Choose maximal uptake of "
        "1 U/T at unit transporter and 1 U available lumen proton equivalents. "
        "Buffer pH outside. No competing spermine in this defined cohort."
    )
    carrier: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    km = parameter(4.2 * U)
    uptake = cycle(
        rate=activity * carrier * lumen * substrate / (km + substrate),
        per_cycle=[move(1, substrate, stored), move(3, lumen, displaced)],
        publish_extent=True,
    )


vesicle = cell.subject("polyamine_vesicle", "compartment")
carrier = cell.stock(vesicle, "active_vpat", U)
pump = cell.stock(vesicle, "active_v_atpase", U)
acid = cell.stock(vesicle, "available_protons", U)
displaced = cell.stock(cytosol, "polyamine_vesicle_displaced_protons", U)
stored = cell.stock(vesicle, "spermidine", U)
transport = PolyamineStorage(carrier=carrier, substrate=spermidine, stored=stored,
                             lumen=acid, displaced=displaced)
recovery = VesicleRecovery(pump=pump, acid=acid, displaced=displaced,
                           atp=atp_c, adp=adp_c).named("polyamine_vesicle_recovery")
parts: tuple[Component, ...] = (
    transport, recovery,
    *(part for protein in (carrier, pump) for part in (
        synthesis(protein, 0 * U / T, source="No new protein during the added pulse."),
        degradation(protein, 0.1 / T, source="Borrow 10 T mean lifetime from l08_vglut1."),
    )),
)
# Seed 1 U each carrier, pump, acid and cytosolic spermidine. Without
# recovery the initial acid supply permits at most one third U uptake.
start: dict[Stock, Quantity] = {s: 0 * U for s in (carrier, pump, acid, displaced, stored)}
