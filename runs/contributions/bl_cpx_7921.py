'Human Complex Portal CPX-7921, complex-9606.tsv line 1204. SCF E3 ubiquitin ligase complex, FBXO8 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO8 Q9NRD0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 34445249, 31024008, 18094045, 15520277.'

# Assume a cytosol-accessible fraction in light of the ARF6 association proposed by CPX-7921.
# The inferred SCF assembly holds one FBXO8 and one whole preactivated SKP1, CUL1 and RBX1 set.
# No substrate identity or transfer rate follows from these annotations.
# Binding sequesters a set from FBXO17 recruitment and nuclear exchange. Count one core per
# occupied tetramer, including its activation state, until release or intact loss. No new core
# source is assumed.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.
# Free FBXO8 starts at 1 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T. Supply
# combines synthesis, maturation and delivery at 0.1 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_fbxo17 import core as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-7921, complex-9606.tsv line 1204. SCF E3 ubiquitin ligase complex, FBXO8 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO8 Q9NRD0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 34445249, 31024008, 18094045, 15520277. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_fbxo8", U)
pair = cell.stock(cytosol, "cpx_7921_skp1_cul1_rbx1_fbxo8", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_7921_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_7921_tetramer_access"),
    degradation(pair, 0.05 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
    Access(pool=right).named("cpx_7921_free_chain_access"),
    synthesis(right, 0.1 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 1 * U,
    pair: 0 * U,
}
