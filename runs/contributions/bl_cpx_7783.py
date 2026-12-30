'Human Complex Portal CPX-7783, complex-9606.tsv line 1178. PSPC1 RNA-binding homodimer. PSPC1 Q8WXF1 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974.'

# Human PSPC1 homodimer. Use only free chains outside the existing occupied states.
# Every dimer temporarily withholds two copies of PSPC1 for SFPQ and NONO pairing. Direct
# contact evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_7764 import right as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-7783, complex-9606.tsv line 1178. PSPC1 RNA-binding homodimer. PSPC1 Q8WXF1 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    dimerize = cycle(
        rate=binding * left * left / 2,
        per_cycle=[spend(2, left), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(2, left)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_7783_pspc1_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_7783_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
