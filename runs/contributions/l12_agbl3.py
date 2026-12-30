"""Q8NEM8 RHEA:60004. PMID 25103237 supports CCP3 acidic
residue removal. Assume access to the alpha-tubulin di-, tri- and
tetra-Glu cohorts before commitment to the spastin junction pool.
Return one Glu per cycle. Leave branch-point removal to CCP5.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_ttll13 import tri, tetra
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l12_ttll1 import marked
from runs.contributions.l12_ttll6 import extended
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class TailShortening(Component):
    source = (
        "Assume zinc-loaded cytosolic AGBL3, buffered water and equal "
        "dilute-substrate hazards of 0.5/T at unit enzyme, matching "
        "unit-input TTLL13 elongation. Share each substrate at 2/T. "
        "No claim of measured chain-length preference."
    )
    enzyme: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(longer, capacity=limit * longer, grant=proportional)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    trim = cycle(rate=activity * enzyme * longer,
                 per_cycle=[move(1, longer, shorter), form(1, glu)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_agbl3", U)
# Newly supplied AGBL3 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_agbl3
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as agbl3_location
from runs.nuclear_inventory import cell as agbl3_inventory
from runs.contributions.l09_turnover import Access as agbl3_access
agbl3_unloaded = agbl3_inventory.stock(agbl3_location, "agbl3_unloaded", U)
agbl3_retirement = 0.05 / T

# AGBL3 (UniProt Q8NEM8, RHEA:60004) supplies the cytosol pool read by TailShortening.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "AGBL3", agbl3_unloaded, 0 * U / T,
    source='Finite active CCP3 pulse alongside TTLL13.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    *(TailShortening(enzyme=enzyme, longer=a, shorter=b, glu=glutamate).named(f"agbl3_glu_{i}")
      for i, (a, b) in enumerate(((extended, marked), (tri, extended), (tetra, tri)), 2)),
    *expression_birth.parts,
    degradation(agbl3_unloaded, agbl3_retirement, source="Borrow CCP5 lifetime."),
)
# Weighted Glu count falls by one per trim while the number of sites stays fixed.
start: dict[Stock, Quantity] = {enzyme: 0 * U}
start.update(expression_birth.start)
start[agbl3_unloaded] = 0 * U
parts = (*parts,
    agbl3_access(pool=agbl3_unloaded).named("bl_agbl3_unloaded_access"),
    agbl3_access(pool=enzyme).named("bl_agbl3_competent_access"),
)
