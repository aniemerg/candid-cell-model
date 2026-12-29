"""Q12979, PMID 20962234. ABR binds the PSD-95 PDZ1/2 region.
Mouse synapse data support suppression of basal Rac activity by ABR.
Resolve only the scaffold-associated contribution to Rac turnover in
an optional postsynaptic cohort. Other spine recruitment is possible.
Treat one scaffold as one accessible docking unit, an upper bound on
competition with NR2B retention. Include bound ABR in both totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_arhgap25 import RacGap, rac, inactive, phosphate_c
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_scribble import dlg4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AbrDock(SkaPairing):
    source = "Borrow NR2B docking scale 1/(U T), assume 2 T residence for PDZ-bound ABR."


class SynapticGap(RacGap):
    source = "Assume ARHGAP25 dilute scale 1/(U T) for accessible Rac near docked ABR."


free = cell.stock(cytosol, "synaptic_abr", U)
bound = cell.stock(cytosol, "dlg4_abr", U)
parts: tuple[Component, ...] = (
    AbrDock(first=free, second=dlg4, pair=bound),
    SynapticGap(enzyme=bound, on=rac, off=inactive, pi=phosphate_c),
    Access(pool=free).named("synaptic_abr_access"),
    synthesis(free, 0 * U / T, source="Optional spine ABR supply."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime as for ARHGAP25."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
