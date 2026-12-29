"""Q92905. doi:10.1038/nature13566 human COP9 structure and
deneddylase activation. Select unoccupied CUL5-RBX2 after UBE2F
transfer. Use only COPS5 within the assembled zinc-competent COP9
cohort. Compare stonin recovery, Elongin recruitment and NEDD8
reuse. Bound retains one core, one NEDD8 and one signalosome.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2f import active, nascent
from runs.contributions.l11_ston2_csn import csn, mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CullinRecovery(Component):
    source = (
        "Assume one exposed CUL5 per encounter, effective 1/(U T) "
        "binding and 1/T committed hydrolysis plus release to match "
        "STON2 processing. Assume water buffered and rapid separation "
        "of COP9 after cleavage. Exclude adaptor-bound complexes."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=binding * enzyme * substrate,
                   per_cycle=[move(1, substrate, bound), spend(1, enzyme)])
    cleave = cycle(rate=hydrolysis * bound,
                   per_cycle=[move(1, bound, recovered), form(1, modifier), form(1, enzyme)],
                   publish_extent=True)


bound = cell.stock(cytosol, "cop9_nedd8_cul5_rbx2", U)
parts: tuple[Component, ...] = (
    CullinRecovery(enzyme=csn, substrate=active, bound=bound, recovered=nascent, modifier=mature),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
