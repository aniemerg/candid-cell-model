"""O15400. PMID 15133481 rat liver cell-free fusion. Select
VAMP7 for late endosome to lysosome, preserving the VAMP8 branch
for endosomal mixing. Allow the STX7:STX8 equivalents of the
unoccupied l08_vti1b set to exchange R partners. The Q pair is
a bookkeeping unit. Apply to the committed l09_usp33 cargo pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_vti1b import vti, partners
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_reformation import ready, spent
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp33 import diverted
from runs.contributions.l09_vamp7 import licensed
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HeterotypicFusion(Component):
    source = (
        "Assume one STX7, STX8, VTI1B and VAMP7 per fusion unit. "
        "Use lysosomal VAMP7 competent for both surface and endosome "
        "fusion. Model exchange only during cargo encounter, borrowing "
        "1 T unit association and 1 effective ATP per NSF reset. "
        "One spent lysosome slot returns through l09_reformation."
    )
    set8: Stock = reads_amount(U)
    vti: Stock = reads_amount(U)
    vamp7: Stock = reads_amount(U)
    vamp8: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    nsf: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * U * T), nonnegative=True)
    fusion = parameter(1 / (U * T), nonnegative=True)
    recycling = parameter(1 / (U * U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=encounter * set8 * vti * vamp7 * cargo,
                 per_cycle=[move(1, cargo, docked), spend(1, vti), spend(1, vamp7),
                            spend(1, set8), form(1, vamp8)])
    fuse = cycle(rate=fusion * docked * slot,
                 per_cycle=[move(1, docked, delivered), move(1, slot, spent), form(1, cis)],
                 publish_extent=True)
    reset = cycle(rate=recycling * cis * nsf * atp,
                  per_cycle=[move(1, cis, q), form(1, vti), form(1, vamp7),
                             move(1, atp, adp), form(1, pi)])
    restore = cycle(rate=pairing * q * vamp8, per_cycle=[move(1, q, set8), spend(1, vamp8)])


delivered = cell.stock(lysosome, "delivered_tagged_adrb2", U)
docked, cis, q, vamp8 = (
    cell.stock(cytosol, "stx7_" + name, U)
    for name in ("vamp7_adrb2_mvb", "vamp7_cis", "stx8_pair", "released_vamp8")
)
parts: tuple[Component, ...] = (
    HeterotypicFusion(set8=partners, vti=vti, vamp7=licensed, vamp8=vamp8, cargo=diverted,
                      docked=docked, slot=ready, spent=spent, delivered=delivered, cis=cis, q=q,
                      nsf=nsf, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=partners).named("stx7_partner_access"),
    Access(pool=vti).named("vti1b_access"),
    Access(pool=licensed).named("licensed_vamp7_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (delivered, docked, cis, q, vamp8)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=vamp8).named("bl_l09_stx7_vamp8_access"),
)
