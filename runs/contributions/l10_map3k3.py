"""Q99759 MAP3K3. PMID 10347227 reports direct recombinant MKK6
and MKK7 activation by MEKK3 immunoprecipitates. PMID 8621675
supports selective p38 activation by MKK6. Let both MAP2Ks compete
for one active MEKK3 cohort. MKK7 feeds the existing JNK priming step.
MKK6 can return the dual-site DUSP9 product to the active p38 pool
seen by KHSRP. Leave the PPM1D tyrosine-only intermediate separate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_ksrp import active as p38
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp9 import plain
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mlk3 import resting, active as mkk7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MekkBranch(Component):
    source = (
        "Assume equal competition at a 1 U binding scale. Borrow MLK3 "
        "dual-site stoichiometry and 0.5/T dilute hazard at unit kinase "
        "and ATP. Lump each phosphorylation pair with one ATP-limited "
        "step. Track two phosphates per active product until loss or reset."
    )
    kinase: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    active_six: Stock = reads_amount(U)
    active_seven: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    relay = parameter(0.5 / (U * U * T), nonnegative=True)
    _rate = transfer * kinase * atp / (1 * U + six + seven)
    p38_branch = cycle(rate=_rate * six,
                       per_cycle=[move(1, six, active_six), move(2, atp, adp)], publish_extent=True)
    jnk_branch = cycle(rate=_rate * seven,
                       per_cycle=[move(1, seven, active_seven), move(2, atp, adp)], publish_extent=True)
    restore = cycle(rate=relay * active_six * bare * atp,
                    per_cycle=[move(1, bare, marked), move(2, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_mekk3", U)
six = cell.stock(cytosol, "resting_mkk6", U)
mkk6 = cell.stock(cytosol, "active_mkk6", U)
parts: tuple[Component, ...] = (
    MekkBranch(kinase=active, six=six, seven=resting, active_six=mkk6,
               active_seven=mkk7, bare=plain, marked=p38, atp=atp_c, adp=adp_c),
    Access(pool=resting).named("resting_mkk7_access"),
    synthesis(active, 0 * U / T, source="Optional preactivated MEKK3 pulse."),
    degradation(active, 0.1 / T, source="Borrow MLK3 lifetime 10 T."),
    degradation(mkk6, 0.1 / T, source="Borrow MKK7 active lifetime 10 T."),
)
# Fixed initial MAP2K cohorts. Compare with matched p38 input in plain or marked form.
start: dict[Stock, Quantity] = {active: 0 * U, six: 1 * U, mkk6: 0 * U}
