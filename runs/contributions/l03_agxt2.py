"""Compete with PDC for matrix pyruvate and return alanine to GPT2.

R03 Q9BYV1 row 665283 (IDA, PMID 24586340), RHEA:18393. Restrict the
pulse to R-beta-aminoisobutyrate. No import of peroxisomal AGXT activity
or use of S-BAIBA. Assume rapid product removal by ALDH6A1 supports net
forward flux, with PLP included in the active matrix enzyme stock.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_niaufx import ala
from runs.contributions.l03_aldh6a1 import aldehyde
from runs.contributions.l03_pdk4 import substrate as pyruvate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BAIBATransfer(Component):
    source = (
        "GO:0047305. Use linear dilute-substrate response at 0.3/T per "
        "pyruvate with unit partner pools, matching nominal PDC demand. "
        "Allocate up to one available pyruvate pool per T proportionally."
    )
    active: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    carbonyl: Stock = reads_amount(U)
    alanine: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * active * amino * acceptor,
        per_cycle=[spend(1, amino), spend(1, acceptor), form(1, carbonyl), form(1, alanine)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_agxt2", U)
baiba = cell.stock(matrix, "r_beta_aminoisobutyrate", U)
reaction = BAIBATransfer(active=active, amino=baiba, acceptor=pyruvate, carbonyl=aldehyde, alanine=ala)
# Newly supplied AGXT2 must acquire pyridoxal 5'-phosphate before catalysis.
# The initial competent amount already includes its ligand. bl_cof_agxt2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as agxt2_location
from runs.nuclear_inventory import cell as agxt2_inventory
from runs.contributions.l09_turnover import Access as agxt2_access
agxt2_unloaded = agxt2_inventory.stock(agxt2_location, "agxt2_unloaded", U)
agxt2_retirement = 0.05 / T

supply = synthesis(agxt2_unloaded, 0.05 * U / T, source="Assume balanced matrix delivery at 1 U.")
loss = degradation(agxt2_unloaded, agxt2_retirement, source="Borrow GPT2 mean lifetime of 20 T.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# At fixed pyruvate delivery add 1 U R-BAIBA. Each extent transfers
# one nitrogen to the C3 skeleton, retaining the C4 skeleton in aldehyde.
start: dict[Stock, Quantity] = {active: 1 * U, baiba: 0 * U}
start[agxt2_unloaded] = 0 * U
parts = (*parts,
    agxt2_access(pool=agxt2_unloaded).named("bl_agxt2_unloaded_access"),
)
