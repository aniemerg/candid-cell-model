"""R-HSA-5389848 PMID 22172991. Supply the existing Arg ternary
docking step from an fMet-initiated monosome. PMC12265510 supports
human leaderless initiation on intact 55S alongside 28S loading.
Choose only the former with permissive mtIF3 and a formylated
initiator. Use a synthetic two-residue tracer with Arg second.
The previous tRNA released by GFM1 here is deacylated mt-tRNA Met.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gtpbp6 import vacant
from runs.contributions.l03_mars2 import second
from runs.contributions.l03_mto1 import gdp
from runs.contributions.l03_terminal_arg import waiting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MonosomeLoading(Component):
    source = (
        "Pool mtIF2 binding with GTP and fMet-tRNA recruitment. "
        "Assume successful message loading triggers release after one "
        "GTP hydrolysis. Buffer water and protons and borrow TUFM "
        "unit encounter times. Protect bound mtIF2."
    )
    enzyme: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    k = parameter(1 / (U * U * U * T), nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=k * enzyme * initiator * fuel * ribosome,
                    per_cycle=[move(1, ribosome, held), spend(1, enzyme), spend(1, initiator),
                               spend(1, fuel)], publish_extent=True)
    initiate = cycle(rate=load * held * message,
                     per_cycle=[move(1, held, product), spend(1, message), form(1, enzyme),
                                form(1, spent), form(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_mtif2", U)
held = cell.stock(matrix, "mtif2_gtp_fmet_55s", U)
message = cell.stock(matrix, "leaderless_terminal_arg_mrna", U)
parts: tuple[Component, ...] = (
    MonosomeLoading(enzyme=active, initiator=second, fuel=gtp, spent=gdp, pi=phosphate,
                    ribosome=vacant, held=held, message=message, product=waiting),
    Access(pool=active).named("mtif2_access"),
    Access(pool=vacant).named("vacant_mito_55s_access"),
    synthesis(active, 0 * U / T, source="Optional monosome loading cohort."),
    degradation(active, 0.1 / T, source="Borrow GTPBP6 free lifetime of 10 T."),
)
# Vary mtIF2 at fixed MTFMT and message. Each captured 55S is
# unavailable to GTPBP6, each initiated particle accepts one Arg ternary.
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U, message: 0 * U}
