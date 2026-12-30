'Human Complex Portal CPX-3361, complex-9606.tsv line 408. bZIP transcription factor complex, CEBPB-CEBPB. CEBPB P17676 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8657121, 23850759, 30566668, 23661758, 28186491.'

# Human CEBPB homodimer. Use the nuclear LAP translation product only.
# Every dimer temporarily withholds two copies of the LAP form of CEBPB for the DAPK1 element.
# Direct contact evidence establishes no additional promoter, RNA or catalytic effect.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Count free chains plus twice the dimer amount together with alternative occupied forms. The
# half factor in the encounter rate removes double counting. Dissociation restores both chains.
# Assume encounter saturation at high free-chain amount. The half scale is empirical.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cebpb import products as cebpb_isoforms
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-3361, complex-9606.tsv line 408. bZIP transcription factor complex, CEBPB-CEBPB. CEBPB P17676 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 8657121, 23850759, 30566668, 23661758, 28186491. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    scale = parameter(2 * U, within=(0.05, 5))
    dimerize = cycle(
        rate=binding * left * left / 2 / (1 + left / scale),
        per_cycle=[spend(2, left), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(2, left)], publish_extent=True,
    )


left = cebpb_isoforms["lap"]
pair = cell.stock(nucleus, "cpx_3361_cebpb_homodimer", U)
route = Assembly(
    left=left, pair=pair,
).named("cpx_3361_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
