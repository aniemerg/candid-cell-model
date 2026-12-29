"""P02549. Human red cell spectrin head-to-head assembly, PMID
1420200. Model one accessible ACTB junction per (SPTA1:SPTB)2,
leaving the other end implicit. In the erythroid pulse replace one
preloaded l12_adducin site with two of each folded chain. Compare
adducin caps and ANK1 recruitment across alpha inputs. Each site
retains two chains of each kind through junction and cap states.
Closed short pulse with no liver-to-erythrocyte abundance transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_adducin import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpectrinAssembly(Component):
    source = (
        "Assume stable lateral dimers forming at 1/(U T). Human "
        "univalent fragments at 37 C gave Ka 1.4e5/M comparable "
        "to dimer self-association. For this local illustration "
        "assign 1 U to 10 micromolar spectrin, giving apparent "
        "tetramer/dimer squared 1.4/U. Choose 0.5/T dissociation "
        "and absorb identical pair symmetry into effective association. "
        "Require ACTB release before dissociation."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(assembled, capacity=limit * assembled, grant=proportional)
    lateral = parameter(1 / (U * T), nonnegative=True)
    head = parameter(0.7 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=lateral * alpha * beta,
                 per_cycle=[spend(1, alpha), spend(1, beta), form(1, dimer)])
    join = cycle(rate=head * dimer * dimer,
                 per_cycle=[spend(2, dimer), form(1, assembled)], publish_extent=True)
    split = cycle(rate=release * assembled, per_cycle=[spend(1, assembled), form(2, dimer)])


alpha, beta, dimer = states = tuple(
    cell.stock(cytosol, name, U) for name in ("folded_spta1", "folded_sptb", "spta1_sptb")
)
parts: tuple[Component, ...] = (SpectrinAssembly(alpha=alpha, beta=beta, dimer=dimer, assembled=sites),)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
