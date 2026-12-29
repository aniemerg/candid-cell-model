"""Q8WUH2. PMID 11278302 mammalian receptor association, release
and ligand-dependent SMAD4 binding. Model only the post-release
cytosolic TRAP1 pulse. PMID 25266290 identifies TGFBRAP1 as VPS3.
Allow unassembled VPS3 to join available VPS8 for beta1 trafficking
instead. Assume these functions compete within the optional pulse.
Leave the pre-existing l11_vps8 pairs intact on this timescale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active, smad4, dual, bound
from runs.contributions.l11_vps8 import tether
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmadDelivery(Component):
    source = (
        "Use active TGFBR1 as a ligand response proxy, 1 U midpoint. "
        "Borrow SMAD2/4 1/(U T) association and 0.5/T escape. Assume "
        "one SMAD4 transferred to one dual phospho-SMAD2 at this "
        "association rate. Apply same encounter to VPS8 commitment."
    )
    free: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * free * partner,
                     per_cycle=[move(1, free, tether), spend(1, partner)])
    capture = cycle(rate=association * free * cargo * signal / (1 * U + signal),
                    per_cycle=[move(1, free, held), spend(1, cargo)])
    release = cycle(rate=escape * held, per_cycle=[move(1, held, free), form(1, cargo)])
    transfer = cycle(rate=association * held * acceptor,
                     per_cycle=[move(1, held, free), move(1, acceptor, product)], publish_extent=True)


vps3, vps8, held = (
    cell.stock(cytosol, name, U) for name in ("released_tgfbrap1", "unpaired_vps8", "tgfbrap1_smad4")
)
parts: tuple[Component, ...] = (
    SmadDelivery(free=vps3, partner=vps8, tether=tether, signal=active, cargo=smad4,
                 held=held, acceptor=dual, product=bound).named("trap1_smad_delivery"),
    Access(pool=vps3).named("tgfbrap1_access"),
    # The dimeric tether assembly here and the CORVET hexamer of
    # l11b_corvet both draw on unpaired VPS8.
    Access(pool=vps8).named("unpaired_vps8_access"),
    Access(pool=held).named("tgfbrap1_smad4_access"),
    Access(pool=dual).named("dual_p_smad2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vps3, vps8, held)}
