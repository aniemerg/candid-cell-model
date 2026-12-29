"""PMC5617662. Mouse muscle and biochemical data support
KLHL31-dependent filamin C ubiquitylation and turnover. Transfer
to an optional skeletal muscle pulse. Use exposed chains in
l12_fbxl22, leaving its cardiac adaptor absent. Assume protected
dimer and sarcoglycan states must dissociate before capture.

Compare fixed FLNC and CUL3 input with increasing free KLHL31
for sarcoglycan reinforcement and proteasome occupancy. Include
one chain per tagged, processing and processed unit and two per
dimer. Borrow l05_klhl25 unit encounter rates, one paired CUL3
core per adaptor set and one donor package per committed chain.
No direct transcriptional effect from the JNK association assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_spop as c, l12_fbxl22 as f
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


free = cell.stock(cytosol, "available_klhl31_sets", U)
active = cell.stock(cytosol, "active_klhl31_cul3", U)
parts: tuple[Component, ...] = (
    c.Assembly(core=c.core_c, adaptor=free, active=active).named("assemble_klhl31"),
    c.Tagging(ligase=active, donor=donor, client=f.chain, tagged=f.tagged).named("klhl31_flnc"),
    Access(pool=free).named("klhl31_access"),
    synthesis(free, 0 * U / T, source="Conditional skeletal muscle supply."),
    degradation(free, 0.1 / T, source="Borrow KLHL25 free lifetime of 10 T."),
    degradation(active, 0.1 / T, source="Borrow KLHL25 retirement of intact ligase at 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, active: 0 * U}
