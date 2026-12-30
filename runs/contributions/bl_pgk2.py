"""Conditional human PGK2 connects GAPDH product to the shared ADP pool.

UniProtKB P07205, RHEA:14801, Human-GEM 2.2.0 MAR04368. The cytosolic
monomer assignment is by similarity. A male germ cell scenario can supply
PGK2 independently of PGK1. Borrow the PGK1 dilute rate and equilibrium
ratio (1970) for this same reversible reaction. No isoform-specific kinetic
measurement or subcellular channeling is implied.
"""

from cellmodel import T, U
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_gapdh import GlycolyticPGK, bpg, pg3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

active = cell.stock(cytosol, "active_pgk2", U)
transfer = GlycolyticPGK(
    enzyme=active, donor=bpg, product=pg3, adp=adp_c, atp=atp_c,
).named("bl_pgk2_transfer")
parts = (
    synthesis(active, 0 * U / T, source="Conditional germ cell supply, off by default."),
    degradation(active, 0.05 / T, source="Assume the PGK1 illustrative 20 T mean lifetime."),
    transfer,
)
start = {active: 0 * U}
