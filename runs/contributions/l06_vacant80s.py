"""Move optional vacant couples out of the free ribosome budget.
Compare nonstop recognition and 40S reservation at fixed PELO. One
released subunit of each size per couple. No peptide or rescue client.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_pelo as recognition, l06_abce1 as rescue, l05_processome as ss
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VacantSplitting(Component):
    source = (
        "PMID 21448132 mammalian reconstitution supports vacant 80S "
        "dissociation by PELO/HBS1L and ABCE1. Exclude dormant factor-"
        "occupied particles. Borrow nonstop 1/(U T) recognition and "
        "one effective ATP per split. Pool HBS1L departure and hydrolysis "
        "into capture, 2/T access shared with nonstop substrate."
    )
    vacant: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pelo: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ready, capacity=ceiling * ready, grant=proportional)
    capture = cycle(rate=recognition.capture.binding * ready * vacant,
                    per_cycle=[move(1, vacant, bound), move(1, ready, spent), form(1, pi)])
    split = cycle(rate=rescue.rescue.binding * bound * enzyme * atp,
                  per_cycle=[spend(1, bound), form(1, small), form(1, large), form(1, pelo),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


vacant = cell.stock(cytosol, "vacant_80s_couples", U)
bound = cell.stock(cytosol, "pelo_vacant_80s", U)
parts: tuple[Component, ...] = (
    VacantSplitting(vacant=vacant, ready=recognition.ready, spent=rescue.spent, bound=bound,
                    pelo=rescue.pelo, enzyme=rescue.active, small=ss.mature, large=ss.spare,
                    atp=rescue.atp_c, adp=rescue.adp_c, pi=rescue.phosphate_c),
)
start: dict[Stock, Quantity] = {vacant: 0 * U, bound: 0 * U}
