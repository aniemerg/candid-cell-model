"""Compare free PKA and PKIG binding during a neuronal cAMP pulse
with matched ARPP16 and variable MAST3. Count docked in both ARPP16
and PKA. A marked molecule carries exactly one transferred phosphate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArppPartition(Component):
    source = (
        "O60307 RHEA:17989. PMID 28167675 striatal ARPP16, eLife "
        "24998 Fig 1 and mutual inhibition model. Approximate reciprocal "
        "suppression by exclusive initial S46 or S88 marking during a "
        "short pulse. Resolve PKA binding to represent enzyme competition, "
        "with S46 blocking productive capture. Omit double marks, MAST3 "
        "feedback and dephosphorylation. Assume equal unit encounter "
        "hazards at 1 U ATP, 1 T docking lifetime and twice unit capacity."
    )
    mast: Stock = reads_amount(U)
    pka: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    s46: Stock = reads_amount(U)
    s88: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    exits = share(bound, capacity=ceiling * bound, grant=proportional)
    inhibit = cycle(rate=marking * mast * substrate * atp,
                    per_cycle=[move(1, substrate, s46), move(1, atp, adp)], publish_extent=True)
    dock = cycle(rate=association * pka * substrate,
                 per_cycle=[move(1, substrate, bound), spend(1, pka)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, substrate), form(1, pka)])
    oppose = cycle(rate=turnover * bound * atp,
                   per_cycle=[move(1, bound, s88), move(1, atp, adp), form(1, pka)], publish_extent=True)


active, bare, bound, first, second = (
    cell.stock(cytosol, name, U) for name in (
        "active_mast3", "arpp16", "pka_arpp16", "arpp16_ps46", "arpp16_ps88",
    )
)
# Newly supplied MAST3 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_mast3
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as mast3_location
from runs.nuclear_inventory import cell as mast3_inventory
from runs.contributions.l09_turnover import Access as mast3_access
mast3_unloaded = mast3_inventory.stock(mast3_location, "mast3_unloaded", U)
mast3_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    ArppPartition(mast=active, pka=pka, substrate=bare, bound=bound,
                  s46=first, s88=second, atp=atp_c, adp=adp_c),
    synthesis(mast3_unloaded, 0 * U / T, source="Optional neuronal active MAST3 cohort."),
    degradation(mast3_unloaded, mast3_retirement, source="Borrow PKA 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, bare, bound, first, second)}
start[mast3_unloaded] = 0 * U
parts = (*parts,
    mast3_access(pool=mast3_unloaded).named("bl_mast3_unloaded_access"),
    mast3_access(pool=active).named("bl_mast3_competent_access"),
)
