'Human Complex Portal CPX-71, complex-9606.tsv line 21. bZIP transcription factor complex, CEBPA-CEBPA. CEBPA P49715 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8657121, 23850759, 28186491, 23661758.'

# Human CEBPA homodimer. Use p42 CEBPA only, excluding the p30 cohort.
# Every dimer temporarily withholds two copies of p42 CEBPA for CDK2 binding. Direct contact
# evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cebpa import p42 as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-71, complex-9606.tsv line 21. bZIP transcription factor complex, CEBPA-CEBPA. CEBPA P49715 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8657121, 23850759, 28186491, 23661758. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.2 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    dimerize = cycle(
        rate=binding * left * left / 2,
        per_cycle=[spend(2, left), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(2, left)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_71_cebpa_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_71_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
