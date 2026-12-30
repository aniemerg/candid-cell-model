"""Cytosolic PGP competes with GPD1 and releases lactate for MCT1.

Supply active enzyme with a phospholactate pulse alongside glycerol
3-phosphate. Count one phosphate for each hydrolysis and one retained
C3 unit. The two products enter the shared glycerol and lactate pools.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_gpcpd1 import glycerol3p
from runs.contributions.l01_lipe import glycerol
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MetaboliteRepair(Component):
    source = (
        "R03 A6NDG6 rows 5482 (IDA), 5493 (TAS). Rows 5469-73 are "
        "IEA/ISS and do not identify a tyrosine substrate. PMC4743820, "
        "mammalian glycerol 3-phosphate hydrolysis, and PMID 27294321, "
        "2-phospho-L-lactate repair, support two metabolite routes. "
        "Assume mutually exclusive binding with equal 1 U scales and one "
        "turnover per T at saturation. GPD1 and PGP can jointly draw up "
        "to twice this unit-input hazard. Water and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    gp: Stock = reads_amount(U)
    pl: Stock = reads_amount(U)
    glycerol: Stock = reads_amount(U)
    lactate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gp, capacity=ceiling * gp, grant=proportional)
    _rate = turnover * enzyme / (gp + pl + 1 * U)
    release = cycle(
        rate=_rate * gp, per_cycle=[move(1, gp, glycerol), form(1, pi)], publish_extent=True,
    )
    repair = cycle(
        rate=_rate * pl, per_cycle=[move(1, pl, lactate), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_pgp", U)
pl = cell.stock(cytosol, "phospho_l_lactate", U)
reaction = MetaboliteRepair(
    enzyme=active, gp=glycerol3p, pl=pl, glycerol=glycerol, lactate=lactate, pi=phosphate_c,
)
# Newly supplied PGP must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_pgp
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as pgp_location
from runs.nuclear_inventory import cell as pgp_inventory
from runs.contributions.l09_turnover import Access as pgp_access
pgp_unloaded = pgp_inventory.stock(pgp_location, "pgp_unloaded", U)
pgp_retirement = 0.1 / T

supply = synthesis(pgp_unloaded, 0 * U / T, source="No new active PGP during this optional pulse.")
loss = degradation(pgp_unloaded, pgp_retirement, source="Assume lifetime ten times catalytic duration.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, pl: 0 * U}
start[pgp_unloaded] = 0 * U
parts = (*parts,
    pgp_access(pool=pgp_unloaded).named("bl_pgp_unloaded_access"),
    pgp_access(pool=active).named("bl_pgp_competent_access"),
)
