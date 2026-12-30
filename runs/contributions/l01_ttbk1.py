"""Separate the soluble TTBK1-marked tau cohort from repeat-site tau.

OPM-Q5TCY1-P10636. PMC7138307 Figs 1-2 reports direct Ser422
phosphorylation and nearly all pSer422 signal in the soluble fraction
in HEK293 cells expressing human tau with TTBK1. Use Ser422 as a
reporter of the poorly binding population. Other modifications can
contribute to that partition. Assume this limiting case applies to
neuronal 4R tau over a short pulse and retain the cohort off lattice.

At fixed soluble tau and ATP compare PHKG1 transfer and MAP7D2 capture
across TTBK1 inputs. Add pSer422 to the sum of free, bound and repeat-
marked tau. One ATP per reporter, no double marks during this interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_mark1 import tau
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tau422(Component):
    source = "PMC7138307. Borrow MARK1 activity on soluble tau. PHKG1 publishes tau sharing."
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    write = cycle(rate=activity * enzyme * free * atp,
                  per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_ttbk1", U)
marked = cell.stock(cytosol, "mapt_4r_pser422", U)
# Newly supplied TTBK1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ttbk1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ttbk1_location
from runs.nuclear_inventory import cell as ttbk1_inventory
from runs.contributions.l09_turnover import Access as ttbk1_access
ttbk1_unloaded = ttbk1_inventory.stock(ttbk1_location, "ttbk1_unloaded", U)
ttbk1_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    Tau422(enzyme=active, free=tau, marked=marked, atp=atp_c, adp=adp_c),
    synthesis(ttbk1_unloaded, 0 * U / T, source="Optional neuronal TTBK1 input."),
    degradation(ttbk1_unloaded, ttbk1_retirement, source="Borrow MARK1 10 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
start[ttbk1_unloaded] = 0 * U
parts = (*parts,
    ttbk1_access(pool=ttbk1_unloaded).named("bl_ttbk1_unloaded_access"),
    ttbk1_access(pool=active).named("bl_ttbk1_competent_access"),
)
