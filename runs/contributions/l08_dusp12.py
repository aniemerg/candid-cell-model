"""Hypothetical effective DUSP12-dependent removal of one ASK1 phosphate.

Q9UNI6 row 873918 (IBA) provides a class, not a specific target.
PMC6850665 Fig. 7 describes ASK1 association and lower ASK1 phosphorylation
in cellular assays. Model this as a single effective reset, without claiming
a purified site-specific rate. PMID 9564042 supports thioredoxin inhibition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import reduced
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AskReset(Component):
    source = (
        "Track one effective activation site in a fixed cytosolic ASK1 pulse. "
        "Dephosphorylated molecules are available for trans-autophosphorylation "
        "by residual active ASK1. Assume fast thioredoxin inhibition with "
        "half effect at 0.5 U reduced protein, half the reference pool. "
        "No thioredoxin consumption. Release phosphate for shared GAPDH."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Assume a 2 T reset time at unit enzyme, comparable to l10_dusp7.
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    sensitivity = parameter(2 / U, nonnegative=True)
    reset = cycle(rate=hydrolysis * enzyme * active,
                  per_cycle=[move(1, active, inactive), form(1, pi)], publish_extent=True)
    restore = cycle(rate=transfer * active * inactive * atp / (1 + sensitivity * inhibitor),
                    per_cycle=[move(1, inactive, active), move(1, atp, adp)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_dusp12", U)
active = cell.stock(cytosol, "phosphorylated_ask1", U)
inactive = cell.stock(cytosol, "dephosphorylated_ask1", U)
route = AskReset(enzyme=enzyme, active=active, inactive=inactive, inhibitor=reduced,
                 atp=atp_c, adp=adp_c, pi=phosphate_c)
# Newly supplied DUSP12 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_dusp12
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as dusp12_location
from runs.nuclear_inventory import cell as dusp12_inventory
from runs.contributions.l09_turnover import Access as dusp12_access
dusp12_unloaded = dusp12_inventory.stock(dusp12_location, "dusp12_unloaded", U)
dusp12_retirement = 0.1 / T

supply = synthesis(dusp12_unloaded, 0.1 * U / T, source="Assume balanced supply at 1 U.")
loss = degradation(dusp12_unloaded, dusp12_retirement, source="Assumed 10 T lifetime longer than reset.")
parts: tuple[Component, ...] = (route, supply, loss)
# Seed active ASK1 explicitly. Each full cycle consumes one shared ATP.
start: dict[Stock, Quantity] = {enzyme: 1 * U, active: 0 * U, inactive: 0 * U}
start[dusp12_unloaded] = 0 * U
parts = (*parts,
    dusp12_access(pool=dusp12_unloaded).named("bl_dusp12_unloaded_access"),
)
