"""R-HSA-548884. M8B can re-enter the ER calnexin cycle before ERAD.

Choose UGGT1 for this cohort. Human substrate profiling (eLife 63997)
supports broader access than UGGT2. Assume a persistent non-native
region recognizable on M8B after EDEM2 trimming or Golgi return. One
reglucosylation competes with further mannose loss and uses the shared
luminal donor. Preserve the client during the lectin pass. Deglucosylation
returns glucose to ADPGK and makes M8B eligible again for either fate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_man1b1 import returned
from runs.contributions.l02_uggt2 import donor, udp
from runs.contributions.l06_canx import canx, enzyme
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class M8Reentry(Component):
    source = (
        "PMC6589386 for the lectin cycle. Borrow UGGT2 transfer "
        "0.5/(U² T) and l06_canx 1 T dwell, 1/(U T) engagement and "
        "glucosidase II low-load trimming. Assume trace M8B relative "
        "to hydrolase capacity. No change in folding state on release."
    )
    transferase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    lectin: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    cut = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * transferase * sugar * acceptor,
        per_cycle=[move(1, sugar, spent), move(1, acceptor, mono)],
        publish_extent=True,
    )
    bind = cycle(
        rate=capture * lectin * mono,
        per_cycle=[spend(1, lectin), move(1, mono, complexed)],
    )
    depart = cycle(
        rate=off * complexed,
        per_cycle=[form(1, lectin), move(1, complexed, after)],
    )
    trim = cycle(
        rate=cut * hydrolase * after,
        per_cycle=[move(1, after, acceptor), form(1, released)],
        publish_extent=True,
    )


uggt1 = cell.stock(cytosol, "er_luminal_uggt1", U)
mono = cell.stock(cytosol, "er_glc1_m8b", U)
bound = cell.stock(cytosol, "er_canx_glc1_m8b", U)
after = cell.stock(cytosol, "er_released_glc1_m8b", U)
reaction = M8Reentry(
    transferase=uggt1, sugar=donor, spent=udp, acceptor=returned, mono=mono, lectin=canx,
    complexed=bound, after=after, hydrolase=enzyme, released=glucose,
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=returned).named("er_m8b_access"), Access(pool=canx).named("canx_access"),
    synthesis(uggt1, 0.2 * U / T, source="Borrow balanced 1 U UGGT2 delivery."),
    degradation(uggt1, 0.2 / T, source="Borrow UGGT2 mean lifetime of 5 T."),
)
start: dict[Stock, Quantity] = {uggt1: 1 * U, mono: 0 * U, bound: 0 * U, after: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_uggt1 = measured_lifetime("UGGT1", uggt1)
parts = life_uggt1.renew(parts)
start.update(life_uggt1.start)
