"""PMID 12505983. Lysosomal membrane assays including human
LAMP2A support CTSA-dependent receptor loss. Restrict to a free
docking unit accessible in a permissive membrane domain. Model
commitment of mature CTSA before a composite cleavage step. Pool
tail processing by the unidentified membrane protease and luminal
CTSA cleavage. No independent CTSA cut of full-length substrate
or turnover of an assembled CMA pore is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_lamp2a import receptor
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_ctsa import free, lysosome
from runs.nuclear_inventory import cell


class DockingSiteRetirement(AggrecanCollagenase):
    source = (
        "Assume 1/(U T) commitment as for GLB1 protection and 1 T "
        "processing with permissive membrane protease and water. "
        "Count one limiting receptor per functional docking unit."
    )


held, remnant, luminal = states = tuple(cell.stock(lysosome, name, U) for name in (
    "ctsa_lamp2a_committed", "lamp2a_membrane_tail_remnants", "lamp2a_luminal_fragment",
))
parts: tuple[Component, ...] = (
    DockingSiteRetirement(enzyme=free, substrate=receptor, bound=held, residual=remnant,
                          released=luminal, finish=1 / T),
)
# Compare GAPDH uptake at fixed CTSA as GLB1 binds free sites.
# Count held once per CTSA and LAMP2A. Each fragment pair is one
# retired docking unit. l09_plin2 already allocates free receptors.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
