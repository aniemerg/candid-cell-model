"""Q9Y2R0. Limit initial MITRAC recruitment by free COA3 supply.

PMC5055049 supports early C12ORF62 and MITRAC12 association with
COX1 intermediates. Select a COX14-first pulse joining the existing
COX14:COA3:COX1 cohort after COA3 recruitment. Resolve factor order
at completed COX1 as a proxy without altering translation. Use only
new unpaired input. After COX4I1 and partners arrive, both factors
recycle in a shared unit and retire through l02_cox14.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox14 import co1, held
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyMitrac(Component):
    source = (
        "Use l02_cox14 unit capture and recruitment rates, 2 T "
        "reversible dwell without COA3. Assume protection from "
        "AFG3L2 while associated. Matrix indexes inner membrane."
    )
    first: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * client * first, per_cycle=[move(1, client, intermediate), spend(1, first)])
    escape = cycle(rate=off * intermediate, per_cycle=[move(1, intermediate, client), form(1, first)])
    assemble = cycle(rate=recruit * intermediate * second,
                     per_cycle=[move(1, intermediate, joined), spend(1, second)], publish_extent=True)


first = cell.stock(matrix, "free_cox14", U)
second = cell.stock(matrix, "free_coa3", U)
intermediate = cell.stock(matrix, "mitrac_cox14_co1", U)
# Mathieson PMID 29449567 hepatocyte gene half-lives 91.31, 95.556 h.
# Borrow l03_slc25a13 10 min/T and apply mean to unpaired COA3 only.
# PMID 35579278 total 659000 copies cannot identify free fraction.
loss = 0.693147 / (93.433 * 6 * T)
parts: tuple[Component, ...] = (
    Access(pool=intermediate).named("cox14_co1_access"),
    Access(pool=second).named("unpaired_coa3_access"),
    EarlyMitrac(first=first, client=co1, intermediate=intermediate, second=second, joined=held),
    synthesis(second, 0 * U / T, source="Optional imported COA3 pulse."),
    degradation(second, loss, source="Mean hepatocyte proxy for unpaired COA3."),
)
# Replace part of paired capacity with the individual proteins.
# Compare COX4I1 entry across COA3 pulses. Intermediate holds
# COX14 and COX1 only. Include released pairs in both factor totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, second, intermediate)}
