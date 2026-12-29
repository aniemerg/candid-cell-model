"""An alternative path from the same phosphorylated UPF1 cohort to XRN1.

Reactome R-HSA-927813 (cytosol, Cho et al. 2009, Lai et al. 2012)
supports PNRC2 bridging phospho-UPF1 and DCP1A. Resolve that subassembly
because simultaneous occupancy with all SMGs is uncertain. Assume the
existing phospho-UPF1 marker represents a competent multisite state.
Share the incoming allocation with l10_smg7. Model extra, exchangeable
DCP1A distinct from the permissive background of l04_dcp2. A single
hydrolysis releases both adaptors. Pool UPF1 resetting into release.

Assume sequential 1 T encounters at unit partners, matching SMG5/7.
Reuse DCP2 activity and cap accounting. Closed adaptor pulses, one
equivalent of each per complete bridge, no inferred expression levels.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_dcp2 as decay, l04_smg1 as nmd
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecappingBridge(Component):
    source = "R-HSA-927813. Bound message carries UPF1 until DCP2 releases its cap."
    incoming: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    bridged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=binding * incoming * adaptor,
        per_cycle=[spend(1, incoming), spend(1, adaptor), form(1, captured)],
    )
    recruit = cycle(
        rate=binding * captured * activator,
        per_cycle=[spend(1, captured), spend(1, activator), form(1, bridged)],
    )
    decap = cycle(
        rate=decay.decapping.activity * enzyme * bridged,
        per_cycle=[
            spend(1, bridged), form(1, adaptor), form(1, activator),
            form(1, reader), form(1, body), form(1, cap),
        ], publish_extent=True,
    )


pnrc2 = cell.stock(cytosol, "available_pnrc2", U)
dcp1a = cell.stock(cytosol, "available_dcp1a", U)
captured = cell.stock(cytosol, "pnrc2_phospho_upf1_rna", U)
bridged = cell.stock(cytosol, "dcp1a_pnrc2_phospho_upf1_rna", U)
bridge = DecappingBridge(
    incoming=nmd.marked, adaptor=pnrc2, activator=dcp1a, captured=captured, bridged=bridged,
    enzyme=decay.dcp2, reader=nmd.upf1, body=decay.body, cap=decay.cap,
)
parts: tuple[Component, ...] = (bridge,)
start: dict[Stock, Quantity] = {pnrc2: 0.5 * U, dcp1a: 0.5 * U, captured: 0 * U, bridged: 0 * U}
