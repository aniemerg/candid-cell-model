"""Q8N0S6, human CCAN cryo-EM PMID 35525244. Resolve one
CENP-L:N pair associated with a CENP-C-bearing renewed position.
Treat as an effective contact, without selecting a particular
CENP-N nucleosome geometry. Assume LN-first assembly can coexist
with the existing direct HIKM capture. Retain LN after handoff.
Pesenti et al. (PMC6162344), human kinetochore reconstitution,
found OP binding with LN and HIKM together. Assume one composite
site per completed contact. This is a second attribute of the same
position. Count site plus OP-bound and later states against completed
contacts. Free O limits occupancy through the existing P/O route.
Keep the original CENP-T presentation and phosphorylation owners.

Compare free CENP-M and later CENP-T presentation at matched
renewal and varying CENP-L. Each contact reserves a position.
Count the pair, contact and cumulative handoff in both L and N
inventories. Use the interphase window for both recruitment steps.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_cenpm as inner, l07_cenpp as po
from runs.contributions.l07_cenph import CenpHK, RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class LnAssembly(Component):
    source = "Borrow CENP-HK 1 T unit encounter, 2 T residence and existing HIKM capture."
    pair: Stock = reads_amount(U)
    position: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    op_site: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=on * pair * position * (1 - inner.renewal.renewal.mitotic),
                 per_cycle=[move(1, position, occupied), spend(1, pair)])
    leave = cycle(rate=off * occupied, per_cycle=[move(1, occupied, position), form(1, pair)])
    complete = cycle(rate=inner.assembly.association * occupied * factor * partners
                     * (1 - inner.renewal.renewal.mitotic),
                     per_cycle=[move(1, occupied, ready), spend(1, factor), spend(1, partners),
                                form(1, op_site)],
                     publish_extent=True)


l_chain, n_chain, pair, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_cenpl", "free_cenpn", "free_cenp_ln", "cenp_ln_renewed_position",
))
parts: tuple[Component, ...] = (
    CenpHK(scaffold=l_chain, partner=n_chain, assembled=pair).named("cenp_ln"),
    RemodelerAccess(pool=pair).named("cenp_ln_access"),
    RemodelerAccess(pool=held).named("cenp_ln_position_access"),
    RemodelerAccess(pool=inner.cenpm).named("cenpm_convergence"),
    LnAssembly(pair=pair, position=inner.renewal.deposited, occupied=held, factor=inner.cenpm,
               partners=inner.partners, ready=inner.occupied, op_site=po.site),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

