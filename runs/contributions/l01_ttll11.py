"""TTLL11 primary-chain rescue of the CCP1 lattice product.

doi:10.1126/sciadv.adw1561 shows primary-chain extension of truncated
tubulin variants. Approximate the first alpha-Delta2 Glu addition as
restoring the detyrosinated lattice substrate. Borrow ATP cost alone
from Q8NHH1 RHEA:60144, buffering protons. Longer tails are unresolved.
At fixed CCP1 pulse, increasing active TTLL11 diverts dimers from
Delta2 disassembly back toward VASH2-module release for TTL. Every
repair preserves dimer count and binds one Glu, reversing CCP1 loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ccp1 import delta
from runs.contributions.l12_vash2 import trimmed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class TTLL11(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow illustrative TTLL6 basal activity and CCP1 lattice access.
    limit = parameter(1 / T, nonnegative=True)
    access = share(short, capacity=limit * short, grant=proportional)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    repair = cycle(rate=activity * enzyme * short * glu * atp,
                   per_cycle=[move(1, short, detyr), spend(1, glu),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ttll11", U)
# Newly supplied TTLL11 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ttll11
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ttll11_location
from runs.nuclear_inventory import cell as ttll11_inventory
from runs.contributions.l09_turnover import Access as ttll11_access
ttll11_unloaded = ttll11_inventory.stock(ttll11_location, "ttll11_unloaded", U)
ttll11_retirement = 0.05 / T

# TTLL11 (UniProt Q8NHH1, RHEA:60144) supplies the cytosol pool read by TTLL11.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "TTLL11", ttll11_unloaded, 0.05 * U / T,
    source='Assume maintenance of 1 U active enzyme.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    TTLL11(enzyme=active, short=delta, detyr=trimmed, glu=glutamate,
           atp=atp_c, adp=adp_c, pi=phosphate_c),
    *expression_birth.parts,
    degradation(ttll11_unloaded, ttll11_retirement, source="Borrow TTLL6 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
start.update(expression_birth.start)
start[ttll11_unloaded] = 0 * U
parts = (*parts,
    ttll11_access(pool=ttll11_unloaded).named("bl_ttll11_unloaded_access"),
    ttll11_access(pool=active).named("bl_ttll11_competent_access"),
)
