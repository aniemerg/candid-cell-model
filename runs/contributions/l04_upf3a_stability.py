"""PMIDs 19503078 and 35451084. Model competition for mobile
UPF2 as a stability switch in the human cytosolic surveillance
cohort. Assume rapid clearance applies only to free UPF3A. The
UPF2-bound fraction can accept an EJC already retained by CASC3,
complementing RNA-first capture in l05_upf3a. This encounter order
is hypothetical. Handoff releases CASC3 while retaining the same
reader, message and two UPF factors up to l05_upf3a handoff.
Compare a fixed UPF3A pulse across UPF2 amounts for UPF3A survival
and UPF2 available to DHX34. Include pair and committed in both
factor totals. l06_robo32 allocates free UPF3B.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_casc3 as retained, l05_upf3a as backup
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BackupTransfer(Component):
    source = "Borrow CASC3 1/(U T) handoff for preassembled UPF2:UPF3A."
    pair: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=transfer * pair * junction,
                 per_cycle=[move(1, junction, committed), spend(1, pair), form(1, factor)],
                 publish_extent=True)


pair = cell.stock(cytosol, "protected_upf2_upf3a", U)
parts: tuple[Component, ...] = (
    Access(pool=backup.factor).named("upf3a_access"),
    Access(pool=pair).named("protected_upf3a_access"),
    # Match RNA-first UPF2 binding, assume 2 T residence.
    CapPartner(cap=backup.factor, partner=backup.upf2, occupied=pair,
               association=1 / (U * T)).named("upf3a_stabilization"),
    BackupTransfer(pair=pair, junction=retained.retained, factor=retained.factor, committed=backup.committed),
    synthesis(backup.factor, 0 * U / T, source="Optional cytosolic delivery, pulse comparison by default."),
    degradation(backup.factor, 0.2 / T, source="Assume 5 T exposed lifetime, five RNA handoff times."),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
