"""Human-GEM MAR04666 RHEA:10489. PMID 7766710 measured MTHFS
activity in human liver mitochondrial matrix. Model a separate
cohort from l06_mthfs with 15/85 the cytosolic active amount,
assuming the reported cytoplasmic 85% activity fraction, all other
activity mitochondrial and equivalent specific activities.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_mthfd2l import methenyl
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixFormylCyclization(Component):
    source = (
        "Purified human CA46 mitochondrial MTHFS, PMID 7766710, Km "
        "4.7 micromolar racemic 5-formyl-THF monoglutamate and 22 "
        "micromolar ATP. Borrow their ratio with monoglutamate midpoint "
        "arbitrarily 1 U. Independent saturation and one turnover/T "
        "at saturation. Assume the local folate pool has matched tails."
    )
    active: Stock = reads_amount(U)
    store: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    close = cycle(rate=k * active * store / (1 * U + store) * atp / ((22 / 4.7) * U + atp),
                  per_cycle=[move(1, store, ring), move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_mthfs", U)
store = cell.stock(matrix, "five_formyl_thf", U)
route = MatrixFormylCyclization(active=active, store=store, ring=methenyl, atp=atp_m, adp=adp_m, pi=phosphate)
parts: tuple[Component, ...] = (
    route,
    degradation(active, 0.1 / T, source="Borrow the cytosolic MTHFS 10 T lifetime."),
    synthesis(active, (0.1 * 15 / 85) * U / T, source="Balance estimated active fraction."),
)
# With equal stored pulses vary ATP and follow MTHFD2L ring opening.
# Each mobilized folate retains its C1 and costs ATP without NADH gain.
start: dict[Stock, Quantity] = {active: (15 / 85) * U, store: 0 * U}
