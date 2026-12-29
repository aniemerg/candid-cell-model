"""Q9HAV7 PMID 28848044 and PMC11500471. GRPEL1 is the exchange
factor for matrix HSPA9. Use the ALDH18A1 pulse as a model client
as in l03_grpel2. Both dimers compete for the same ADP state.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import active, motor, bound, adp_m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MotorExchange(Component):
    source = (
        "Assume one GRPEL1 dimer per motor, at a unit encounter "
        "slope like GRPEL2. Use a 1 T mean release interval versus "
        "10 T spontaneous release. Return nucleotide-free HSPA9. "
        "ATP is spent during the next pull. Fold client on release."
    )
    factor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    k = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * factor * loaded,
                 per_cycle=[spend(1, factor), spend(1, loaded), form(1, occupied)])
    exchange = cycle(rate=k * occupied,
                     per_cycle=[spend(1, occupied), form(1, factor), form(1, free),
                                form(1, client), form(1, nucleotide)], publish_extent=True)


factor = cell.stock(matrix, "available_grpel1_dimer", U)
occupied = cell.stock(matrix, "grpel1_hspa9_adp_aldh18a1", U)
# PMID 29449567 Data 2 row 1891. Approximate available dimer
# turnover with human hepatocyte mean total half-life at 10 min/T.
loss = 0.693147 / (((110.321 + 119.677) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    MotorExchange(factor=factor, loaded=bound, occupied=occupied, free=motor,
                  client=active, nucleotide=adp_m),
    Access(pool=factor).named("grpel1_access"),
    synthesis(factor, loss * (1 * U), source="Balance an illustrative unit free dimer."),
    degradation(factor, loss, source="Use total half-life proxy only while unbound."),
)
# Compare ATP5F1B import at fixed motor and varying GRPEL1. Both
# occupied and GRPEL2-paused forms retain one HSPA9, ADP and client.
start: dict[Stock, Quantity] = {factor: 1 * U, occupied: 0 * U}
