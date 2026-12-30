'Human Complex Portal CPX-6521, complex-9606.tsv line 867. bZIP transcription factor complex, ATF4-ATF4. ATF4 P18848 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 28566324.'

# Human ATF4 homodimer. Assume rapid nuclear access of cytosol-indexed ATF4 as in l04_atf4_fos.
# Every dimer temporarily withholds two copies of ATF4 for the c-Fos pair. Direct contact
# evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_atf4_nfe2l2 import factor as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-6521, complex-9606.tsv line 867. bZIP transcription factor complex, ATF4-ATF4. ATF4 P18848 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 28566324. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.12 / (U * T), nonnegative=True)
    release = parameter(0.08 / T, nonnegative=True)
    dimerize = cycle(
        rate=binding * left * left / 2,
        per_cycle=[spend(2, left), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(2, left)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_6521_atf4_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_6521_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
