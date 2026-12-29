"""R-HSA-442832, PMID 16854367. In vitro PAK phosphorylation
at predominant Ser113 reduces actin binding without a requirement
for translocation in A7r5 cells. Select PAK3 by family analogy.
Compare central L1CAM delivery across PAK3 pulses with fixed PAK1.
Count one cortactin and one extra phosphate per marked state. Held
also retains shootin1a with its original two phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pak3 import active
from runs.contributions.l01_shtn1 import scaffold, marked, engaged, atp_c, adp_c
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CortactinMark(Component):
    source = ("Match TNNI3 PAK3 unit transfer and 4 T effective reset "
              "with buffered phosphatase. Modify accessible free protein "
              "and shootin-bound protein before filament engagement.")
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * plain * atp,
                 per_cycle=[move(1, plain, modified), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=off * modified, per_cycle=[move(1, modified, plain), form(1, pi)])


class WeakClutch(SkaPairing):
    source = ("Preserve shootin binding at unit capture and 2 T dwell "
              "but take the limit of negligible actin transport before "
              "reset. Omit other partners of the modified fraction.")


phospho = cell.stock(cytosol, "cortactin_ps113", U)
held = cell.stock(cytosol, "cortactin_ps113_dual_p_shootin1a", U)
parts: tuple[Component, ...] = (
    CortactinMark(kinase=active, plain=scaffold, modified=phospho,
                  atp=atp_c, adp=adp_c, pi=phosphate_c).named("pak3_cortactin"),
    CortactinMark(kinase=active, plain=engaged, modified=held,
                  atp=atp_c, adp=adp_c, pi=phosphate_c).named("pak3_shootin_clutch"),
    WeakClutch(first=phospho, second=marked, pair=held),
    Access(pool=phospho).named("marked_cortactin_access"),
    Access(pool=held).named("marked_clutch_access"),
    Access(pool=marked).named("dual_p_shootin_access"),
)
start: dict[Stock, Quantity] = {phospho: 0 * U, held: 0 * U}
