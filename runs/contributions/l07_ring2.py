"""A finite nuclear RNF2 supply for the YAF2 form of PRC1.6.

CPX-2557 (inferred) specifies H2AK119 monoubiquitination. Rose et al.
doi:10.7554/eLife.18591 find that both auxiliary proteins and PCGF identity
affect activity in biochemical assays. A matched default to CPX-2305
isolates the effect of changing assembly partners. No quantitative transfer
of stimulation from a different PCGF preparation is intended. The writer
has its own adjustable activity.

This free RNF2 pool excludes the RNF2 already allocated to canonical
PRC1 and AUTS2 cores. Compare equal 0.5 U YAF2 and RYBP cohorts competing
for 0.5 U PCGF6 sets versus a YAF2-only cohort. Both H2A states remain
in the shared inventory and both variants share erasure and compaction.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcgf6 import Assembly, Writer, pcgf6
from runs.contributions.l07_yaf2 import yaf2
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus
from runs.protein_turnover import degradation, synthesis

ring2 = cell.stock(nucleus, "free_rnf2", U)
active = cell.stock(nucleus, "prc16_ring2_yaf2", U)
start: dict[Stock, Quantity] = {ring2: 1 * U, active: 0 * U}
assembly = Assembly(ring=ring2, partners=pcgf6, reader=yaf2, active=active).named("assemble_2557")
writer = Writer(enzyme=active, available=h2a, modified=h2aub).named("write_2557")
parts: tuple[Component, ...] = (
    synthesis(ring2, 0.05 * U / T, source="Match RING1A reference free pool of 1 U."),
    degradation(ring2, 0.05 / T, source="Assume the same free lifetime of 20 T as RING1A."),
    RemodelerAccess(pool=ring2).named("rnf2_access"), assembly, writer,
)
