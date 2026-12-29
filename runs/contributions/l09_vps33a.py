"""Q96AX1. PMID 23901104 supports recruitment of VPS33A via
VPS16. Use one VPS33A per preassembled VPS16-bearing remainder
of HOPS. PMID 25266290 motivates a late endosomal fusion role.
Compare HOOK1 retention and ADRB2 delivery at matched cargo with
varying VPS33A. Hepatocyte totals do not specify free subunits.
Use the optional endosomal HOPS pool separate from RAB2A gain.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_hook1 import site
from runs.contributions.l09_stx7 import docked, ready, delivered, spent, cis
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HopsFusion(Component):
    source = (
        "Assume 1 T assembly and recruitment at unit inputs, "
        "mutually exclusive with HOOK1. One tether per docked "
        "STX7-VAMP7 complex. Assume 2 T abortive residence and "
        "twofold faster completion while bound at equal free slots. "
        "Keep the underlying basal fusion route on unbound cargo."
    )
    subunit: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(2 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * subunit * remainder,
                     per_cycle=[move(1, remainder, tether), spend(1, subunit)])
    recruit = cycle(rate=binding * tether * cargo,
                    per_cycle=[move(1, cargo, held), spend(1, tether)])
    detach = cycle(rate=off * held,
                   per_cycle=[move(1, held, cargo), form(1, tether)])
    fuse = cycle(rate=fusion * held * slot,
                 per_cycle=[move(1, held, lumen), move(1, slot, spent), form(1, tether),
                            form(1, cis)], publish_extent=True)


subunit = cell.stock(cytosol, "free_vps33a", U)
remainder = cell.stock(cytosol, "hops_without_vps33a", U)
held = cell.stock(cytosol, "hops_stx7_vamp7_adrb2", U)
# Each held unit contains a whole docked cargo with SNARE set and
# one complete HOPS contact. Cis reuse follows the existing NSF route.
parts: tuple[Component, ...] = (
    Access(pool=site).named("hops_endosomal_access"),
    Access(pool=docked).named("stx7_docked_access"),
    Access(pool=held).named("vps33a_held_access"),
    # HOPS completion and CORVET core completion (l11b_corvet) both draw
    # on free VPS33A, the subunit the two tethers share.
    Access(pool=subunit).named("vps33a_subunit_access"),
    HopsFusion(subunit=subunit, remainder=remainder, tether=site, cargo=docked,
               held=held, slot=ready, spent=spent, lumen=delivered, cis=cis),
)
start: dict[Stock, Quantity] = {subunit: 0 * U, remainder: 0 * U, held: 0 * U}
