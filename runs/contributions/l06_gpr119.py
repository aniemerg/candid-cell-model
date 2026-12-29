"""Reactome R-HSA-400509. Conditional intestinal K-cell mode.

Human duodenal organoids doi:10.1007/s00125-024-06293-3 support
GPR119 responses and distinguish cAMP elevation from secretory output.
Use a distinct 2-oleoylglycerol input because generic monooleoylglycerol
does not identify the positional isomer. Count one ligand per receptor.
Relay through existing Gs exchange, adenylyl cyclase and cAMP clearance.
Keep GIPR absent in the secreting cell. DPP4 uses the extracellular
GIP(1-42) released from the existing PCSK1-dependent granule pool.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions import l01_gipr as gs, l05_progip as gip
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidSensing(gs.GIPROccupancy):
    source = (
        "Q8TDV5. Borrow GIPR unit encounter and exchange and 2 T residence. "
        "Assume stable GPR119 surface abundance over a short nutrient pulse."
    )


class SensitizedRelease(Component):
    source = (
        "Assume both signals must rise to enhance basal release. Use "
        "0.1 U cAMP half response on the cyclase abundance scale and "
        "1 U calcium as for dense-core fusion. Allow a twofold maximum "
        "rate as an illustrative gain. Neither signal consumed by sensing."
    )
    cyclic: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    basal: Flow = reads_flow(U / T)
    gain = parameter(1, nonnegative=True)
    _joint = cyclic / (0.1 * U + cyclic) * calcium / (1 * U + calcium)
    amplify = control(target=basal, replace=basal.baseline * (1 + gain * _joint))


lipid = cell.stock(cytosol, "outside_2_oleoylglycerol", U)
receptor = cell.stock(cytosol, "surface_gpr119", U)
occupied = cell.stock(cytosol, "gpr119_2_oleoylglycerol", U)
parts: tuple[Component, ...] = (
    LipidSensing(ligand=lipid, receptor=receptor, occupied=occupied,
                 resting=gs.trimer, signal=gs.active, partner=gs.partner, donor=gs.gtp, released=gs.gdp),
    SensitizedRelease(cyclic=camp, calcium=calcium, basal=gip.parts[1].release),
    # Receptor binding here and luminal CEL hydrolysis (l05b_cel_monoacylglycerol)
    # both draw on the agonist, so this pool needs one policy, kept with its owner.
    Access(pool=lipid).named("outside_2_oleoylglycerol_access"),
)
start: dict[Stock, Quantity] = {lipid: 0 * U, receptor: 0 * U, occupied: 0 * U}
