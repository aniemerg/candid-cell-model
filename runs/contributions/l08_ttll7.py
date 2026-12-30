"""Compare VGLUT1 loading at equal positive glutamate and lumen inputs.

Q6ZT98 rows 499970–2, RHEA:60144. PMID 16901895 reports preferential
beta-tubulin modification in HEK293T cells. Count accessible sites on
an existing microtubule cohort. Restrict to the first branch residue
and retain every modified site for this short pulse. Omit elongation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaTubulinInitiation(Component):
    source = (
        "Assume unsaturated inputs, rapid lattice access, buffered protons "
        "and an illustrative 1 T initiation time at unit enzyme, ATP and "
        "glutamate for competition on the VGLUT1 timescale."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    initiate = cycle(
        rate=ligation * enzyme * bare * glu * atp,
        per_cycle=[move(1, bare, marked), spend(1, glu), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_ttll7", U)
bare = cell.stock(cytosol, "beta_tubulin_acceptor", U)
marked = cell.stock(cytosol, "beta_tubulin_branch_glu", U)
reaction = BetaTubulinInitiation(enzyme=enzyme, bare=bare, marked=marked,
                                 glu=glutamate, atp=atp_c, adp=adp_c, pi=phosphate_c)
# Newly supplied TTLL7 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ttll7
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ttll7_location
from runs.nuclear_inventory import cell as ttll7_inventory
from runs.contributions.l09_turnover import Access as ttll7_access
ttll7_unloaded = ttll7_inventory.stock(ttll7_location, "ttll7_unloaded", U)
ttll7_retirement = 0.05 / T

supply = synthesis(ttll7_unloaded, 0.05 * U / T, source="Assume steady supply supporting 1 U.")
loss = degradation(ttll7_unloaded, ttll7_retirement, source="Assume 20 T mean active lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Vary this quarter-ATP-equivalent site cohort to zero. Each marked
# site accounts for one glutamate and one released phosphate.
start: dict[Stock, Quantity] = {enzyme: 1 * U, bare: 0.25 * U, marked: 0 * U}
start[ttll7_unloaded] = 0 * U
parts = (*parts,
    ttll7_access(pool=ttll7_unloaded).named("bl_ttll7_unloaded_access"),
    ttll7_access(pool=enzyme).named("bl_ttll7_competent_access"),
)
