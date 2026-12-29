"""Q99884, RHEA:71263. Human brain proline transporter functional
expression (PMID 7651355) gives an apparent L-proline Km of 6.2 µM.
Borrow PAT4's illustrative 1 µM/U reference, so the synaptic pool
has a 6.2 U midpoint. Use GlyT1b's two-Na, one-Cl uptake kinetics.

Optional neuronal pulse. Each delivered proline is available to
EPRS1 or PAT4. Follow charged tRNA-Pro and the eIF5A-dependent
completion of late translation. Pool cytosolic proline on arrival
without modeling spatial delay between synapse and soma.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_pat1 import free
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_glyt1 import amino_acid_uptake
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


carrier = cell.stock(cytosol, "surface_slc6a7", U)
bath = cell.stock(cytosol, "outside_proline", U)
ProlineEntry = amino_acid_uptake(6.2 * U)
route = ProlineEntry(carrier=carrier, bath=bath, inside=free, no=sodium_out, ni=sodium_in,
                     co=chloride_out, ci=chloride_in).named("synaptic_proline_uptake")
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="No continuing insertion during the synaptic pulse."),
    degradation(carrier, 0.1 / T, source="Borrow GlyT1b 10 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, bath: 0 * U}
