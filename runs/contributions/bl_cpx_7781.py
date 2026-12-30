'Human Complex Portal CPX-7781, complex-9606.tsv line 1176. NONO RNA-binding homodimer. NONO Q15233 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974, 27303796.'

# Human NONO homodimer. Use only free chains outside the existing occupied states.
# Every dimer temporarily withholds two copies of NONO for SFPQ and PSPC1 pairing. Direct
# contact evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.
# Assume encounter saturation at high free-chain amount. The half scale is empirical.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_7765 import right as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-7781, complex-9606.tsv line 1176. NONO RNA-binding homodimer. NONO Q15233 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 22416126, 35886974, 27303796. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    dimerize = cycle(
        rate=binding * left * left / 2 / (1 + left / scale),
        per_cycle=[spend(2, left), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(2, left)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_7781_nono_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_7781_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
