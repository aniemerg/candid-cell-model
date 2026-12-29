"""CPX-26365 ComplexTab line 1785, inferred variant 7 stoichiometry.
One Q8WW35 and one P51808 per motor. Supply the remaining components
as one core with two DYNC2H1 chains in place of assembled passenger
input. Compare KIF3 train loading and retrograde IFT-A return across
DYNLT2B supplies. Each downstream motor retains both light chains,
including through turnaround until the existing active motor loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ift_train import passenger
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l01_dync2i1 import pair


class DyneinLightPair(Component):
    source = (
        "PMID 25205765, human dynein-2 composition. PDB 8RGI resolves "
        "DYNLT2B with DYNLT1. Extrapolate pairing to DYNLT3 here. "
        "Assume cytosolic pairing before completion, 1 T per step at "
        "unit inputs and 2 T dwell before capture as for motor adaptors."
    )
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * two * three, per_cycle=[move(1, two, pair), spend(1, three)])
    split = cycle(rate=release * pair, per_cycle=[move(1, pair, two), form(1, three)])
    finish = cycle(rate=binding * pair * core,
                   per_cycle=[move(1, core, complete), spend(1, pair)], publish_extent=True)


two, three, core = (
    cell.stock(cytosol, name, U) for name in ("free_dynlt2b", "free_dynlt3", "dynein2v7_before_tctex_pair")
)
parts: tuple[Component, ...] = (
    DyneinLightPair(two=two, three=three, pair=pair, core=core, complete=passenger),
    Access(pool=pair).named("dynein2_tctex_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (two, three, core)}
