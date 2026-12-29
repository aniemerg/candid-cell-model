"""Rod inner segment pulse. Vary prenylated PDE6B with matched
PDE6A, PDE6G and AIPL1, starting without preformed l06_pde6a cargo.
Count beta once in each catalytic pair and subsequent holoenzyme,
gamma once in the ternary intermediate and twice from cargo onward.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_pde6a import cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RodPdeAssembly(Component):
    source = (
        "P35913, PMID 19758987 retinal pulse-chase and AIPL1-alpha "
        "interaction, PMID 25809480 rod alpha:beta:gamma2 stoichiometry. "
        "Assume alpha capture then beta incorporation and two gamma "
        "commitments, an accounting order with HSP90 support implicit. "
        "Borrow 1/(U T) unit encounters from PDE6 delivery. Release "
        "AIPL1 after assembly. Only delivered enzyme enters GNAT1 cycling."
    )
    chaperone: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    association = parameter(1 / (U*T), nonnegative=True)
    capture = cycle(rate=association * chaperone * alpha,
                    per_cycle=[move(1, alpha, held), spend(1, chaperone)])
    join = cycle(rate=association * held * beta, per_cycle=[move(1, held, pair), spend(1, beta)])
    first = cycle(rate=2 * association * pair * gamma, per_cycle=[move(1, pair, partial), spend(1, gamma)])
    second = cycle(rate=association * partial * gamma,
                   per_cycle=[move(1, partial, mature), spend(1, gamma), form(1, chaperone)],
                   publish_extent=True)


aipl1, alpha, beta, gamma, held, pair, partial = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "rod_aipl1", "farnesylated_pde6a", "geranylgeranylated_pde6b", "free_rod_pde6g",
        "aipl1_pde6a", "aipl1_pde6ab", "aipl1_pde6abg",
    )
)
parts: tuple[Component, ...] = (
    RodPdeAssembly(chaperone=aipl1, alpha=alpha, beta=beta, gamma=gamma,
                   held=held, pair=pair, partial=partial, mature=cargo),
    *(part for pool, name in ((alpha, "pde6a"), (beta, "pde6b"), (gamma, "pde6g"), (aipl1, "aipl1"))
      for part in (
          Access(pool=pool).named("rod_free_" + name + "_access"),
          synthesis(pool, 0 * U/T, source="Optional mature-chain supply in rods."),
          degradation(pool, 0.1/T, source="Borrow free PDE6 10 T lifetime, protect assembly intermediates."),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
