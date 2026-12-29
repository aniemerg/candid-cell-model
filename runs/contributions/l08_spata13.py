"""Q96N96. PMID 17145773, biochemical Asef2 autoinhibition
and APC binding. Select CDC42, shared with PMID 17599059,
without attributing direct RHOA exchange. Assume a mobile APC
equivalent can leave the cytosolic catenin branch to recruit one
Asef2 at cortex. This spatial partition is provisional because
APC binding regions for the partners differ.

Compare PAR capture of CDC42 and CTNNB1 priming with varying free
Asef2 at matched APC and GTP. Count both partners in recruited
complex and one GDP displaced per activation. Only free GEF turns
over. Existing GAPs reset the shared CDC42.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_fgd5 import gdp as resting, gtp as active
from runs.contributions.l12_apc_axin import apc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AsefContact(TransContact):
    source = "Borrow Tuba scaffold capture at 1/(U T) and 2 T dwell."


class AsefExchange(Component):
    source = "Assume APC-bound Asef2 is relieved of inhibition and match Tuba at 1/(U² T)."
    recruited: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reload = cycle(rate=activity * recruited * off * donor,
                   per_cycle=[move(1, off, on), move(1, donor, displaced)], publish_extent=True)


asef2 = cell.stock(cytosol, "free_spata13", U)
held = cell.stock(cytosol, "cortical_apc_spata13", U)
parts: tuple[Component, ...] = (
    AsefContact(receptor=apc, sites=asef2, occupied=held),
    AsefExchange(recruited=held, off=resting, on=active, donor=gtp, displaced=gdp),
    Access(pool=asef2).named("asef2_access"),
    synthesis(asef2, 0 * U / T, source="Optional Asef2 pulse."),
    degradation(asef2, 0.1 / T, source="Borrow active FGD5 lifetime."),
)
start: dict[Stock, Quantity] = {asef2: 0 * U, held: 0 * U}
