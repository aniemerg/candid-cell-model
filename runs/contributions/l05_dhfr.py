"""Return the cytosolic TYMS product to the SHMT1 folate pool.

Human-GEM MAR04644 gives one DHF per dTMP and MAR04333 supports
NADPH-dependent return to THF. Assume net reduction during a dUMP
pulse with buffered protons. Omit DHFR2, NADH-dependent turnover,
nuclear recruitment and folate chain-length selectivity.

Compare DHFR activity at equal serine and NADPH supply. Gross return
is reduction extent. TYMS transfer extent minus gross return gives
residual DHF for an initially empty cohort. Include methyl-THF alongside
DHF, THF and methylene-THF in the folate balance. SHMT1 can spend returned
THF again, so a change in free THF alone misses reuse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class FolateRecovery(Component):
    source = (
        "P00374 R03 rows 96555 and 96560 (IDA), RHEA:15009. Spend one "
        "NADPH per DHF reduced under shared NADPH allocation. Assume "
        "low substrate occupancy with 1/T demand per U of DHFR at 1 U "
        "NADPH, matching the illustrative MTHFR reduction scale."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * substrate * reduced,
        per_cycle=[spend(1, substrate), spend(1, reduced), form(1, product), form(1, oxidized)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_dhfr", U)
recovery = FolateRecovery(enzyme=active, substrate=dhf, product=thf, reduced=nadph, oxidized=nadp)
# DHFR is now made by the message in l03_dhfr_feedback, which free DHFR
# represses. Free DHFR is drawn by its loss and by that message.
access = Access(pool=active).named("cytosolic_dhfr_access")
loss = degradation(active, 0.05 / T, source="Borrow the illustrative TYMS lifetime of 20 T.")
parts: tuple[Component, ...] = (recovery, access, loss)
start: dict[Stock, Quantity] = {active: 1 * U}
