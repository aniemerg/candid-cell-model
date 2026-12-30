"""Q9UPW5 RHEA:60004 and PMID 21074048 support CCP1 shortening
polyglutamate tails and removing encoded terminal Glu after Tyr loss.
Borrow mammalian activities for human cytosolic CCP1. Resolve distinct
TTLL-marked sites and nascent VASH2 lattice, without assuming overlap.
At fixed VASH2 pulse, longer side chains compete for CCP1 and can spare
detyrosinated dimers for TTL. Delta-2 products remain outside TTL.
Count each shortening as one fewer bound Glu and one free Glu, with
lattice and soluble delta-2 both retained in the dimer balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_ttll13 import tri, tetra
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l12_ttll1 import marked
from runs.contributions.l12_ttll6 import extended
from runs.contributions.l12_vash2 import trimmed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CCP1(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    tetra: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    # Equal apparent affinity, buffered water and active zinc enzyme.
    # Borrow VASH2 turnover, half scale and lattice release. AGBL3
    # owns side-chain access. Share detyr with VASH2 disassembly.
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    release = parameter(0.25 / T, nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(detyr, capacity=limit * detyr, grant=proportional)
    _rate = turnover * enzyme / (half + di + tri + tetra + detyr)
    four = cycle(rate=_rate * tetra, per_cycle=[move(1, tetra, tri), form(1, glu)], publish_extent=True)
    three = cycle(rate=_rate * tri, per_cycle=[move(1, tri, di), form(1, glu)], publish_extent=True)
    two = cycle(rate=_rate * di, per_cycle=[move(1, di, mono), form(1, glu)], publish_extent=True)
    cut = cycle(rate=_rate * detyr, per_cycle=[move(1, detyr, delta), form(1, glu)], publish_extent=True)
    shrink = flow(source=delta, target=soluble, rate=release * delta)


active = cell.stock(cytosol, "active_agtpbp1", U)
delta = cell.stock(cytosol, "nascent_lattice_delta2_dimers", U)
soluble = cell.stock(cytosol, "soluble_delta2_dimers", U)
# Newly supplied AGTPBP1 must acquire Zn(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_agtpbp1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as agtpbp1_location
from runs.nuclear_inventory import cell as agtpbp1_inventory
from runs.contributions.l09_turnover import Access as agtpbp1_access
agtpbp1_unloaded = agtpbp1_inventory.stock(agtpbp1_location, "agtpbp1_unloaded", U)
agtpbp1_retirement = 0.05 / T

# AGTPBP1 (UniProt Q9UPW5, RHEA:60004) supplies the cytosol pool read by CCP1.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "AGTPBP1", agtpbp1_unloaded, 0 * U / T,
    source='Optional active CCP1 pulse alongside AGBL3.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    CCP1(enzyme=active, mono=marked, di=extended, tri=tri, tetra=tetra,
         detyr=trimmed, delta=delta, soluble=soluble, glu=glutamate),
    *expression_birth.parts,
    degradation(agtpbp1_unloaded, agtpbp1_retirement, source="Borrow CCP5 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, delta: 0 * U, soluble: 0 * U}
start.update(expression_birth.start)
start[agtpbp1_unloaded] = 0 * U
parts = (*parts,
    agtpbp1_access(pool=agtpbp1_unloaded).named("bl_agtpbp1_unloaded_access"),
    agtpbp1_access(pool=active).named("bl_agtpbp1_competent_access"),
)
