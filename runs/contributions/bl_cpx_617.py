'Human Complex Portal CPX-617, complex-9606.tsv line 200. bZIP transcription factor complex, CEBPD-CEBPD. CEBPD P49716 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 20102225, 24155666.'

# Human CEBPD homodimer. Use only free chains outside the existing occupied states.
# Every dimer temporarily withholds two copies of CEBPD for ATF4 pairing. Direct contact
# evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6528 import right as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-617, complex-9606.tsv line 200. bZIP transcription factor complex, CEBPD-CEBPD. CEBPD P49716 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491, 20102225, 24155666. Assumed collision kinetics in U and T.'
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


pair = cell.stock(nucleus, "cpx_617_cebpd_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_617_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
