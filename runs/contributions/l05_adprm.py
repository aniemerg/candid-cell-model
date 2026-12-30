"""Hydrolyze an explicitly supplied, free cytosolic ADP-ribose pulse.

R03 Q3LIE5 row 458082 (IDA), RHEA:10412. Human wild-type enzyme kinetics
(PMID 25692488) motivate substrate saturation and preference for linear
ADP-ribose. UniProt Q3LIE5 lists 52 micromol/min/mg with this substrate.
No molecular mass or concentration mapping to U is assumed. Ignore other
substrate turnover in this pulse. Acetyl-ADP-ribose from nuclear SIRT1
is a different molecule and remains in its own pool.

Gross AMP returned equals hydrolysis extent, also the number of ribose
5-phosphate equivalents released. The shared AMP signal affects AMPK.
Count ADP-ribose in the adenylate inventory before hydrolysis, even though
AMP-dependent components only sense the released amount.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdpRiboseHydrolysis(Component):
    source = (
        "Q3LIE5 GO:0047631, GO:0030145. Assume Mn-loaded active enzyme "
        "and buffered water. Synthetic half saturation at a 0.5 U pulse, "
        "initial 0.125 U/T turnover at 0.25 U enzyme on that pulse."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (substrate + half),
        per_cycle=[spend(1, substrate), form(1, amp), form(1, sugar)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_adprm", U)
adpr = cell.stock(cytosol, "adp_ribose", U)
r5p = cell.stock(cytosol, "ribose_5_phosphate", U)
hydrolase = AdpRiboseHydrolysis(enzyme=active, substrate=adpr, amp=amp, sugar=r5p)
# Newly supplied ADPRM must acquire Mn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_adprm
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as adprm_location
from runs.nuclear_inventory import cell as adprm_inventory
from runs.contributions.l09_turnover import Access as adprm_access
adprm_unloaded = adprm_inventory.stock(adprm_location, "adprm_unloaded", U)
adprm_retirement = 0.1 / T

supply = synthesis(adprm_unloaded, 0.025 * U / T, source="Assume production includes Mn loading.")
loss = degradation(adprm_unloaded, adprm_retirement, source="Synthetic 10 T lifetime balancing supply at 0.25 U.")
parts: tuple[Component, ...] = (hydrolase, supply, loss)
start: dict[Stock, Quantity] = {active: 0.25 * U, adpr: 0 * U, r5p: 0 * U}
start[adprm_unloaded] = 0 * U
parts = (*parts,
    adprm_access(pool=adprm_unloaded).named("bl_adprm_unloaded_access"),
    adprm_access(pool=active).named("bl_adprm_competent_access"),
)
