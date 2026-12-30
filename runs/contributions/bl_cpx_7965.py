'Human Complex Portal CPX-7965, complex-9606.tsv line 1217. SCF E3 ubiquitin ligase complex, FBXO25 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO25 Q8TCJ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 34513836, 34445249, 15520277.'

# Assume a nuclear FBXO25 cohort, motivated by histone modification. Each assembled unit
# contains one FBXO25 and a competent SKP1, CUL1 and RBX1 core, retaining its activation state.
# Only assembly is resolved.
# A core held here cannot simultaneously bind KDM2A or FBXL14. Reversible exchange uses the
# same nuclear supply. Client selection and transfer chemistry remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 20 T mean time scale before competing draws.
# Assume bound copies remain protected from turnover over the modeled interval. Dissociation
# returns their components for reuse.
# Free FBXO25 starts at 0.25 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.02 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_kdm2a import core as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-7965, complex-9606.tsv line 1217. SCF E3 ubiquitin ligase complex, FBXO25 variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, FBXO25 Q8TCJ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 34513836, 34445249, 15520277. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


right = cell.stock(nucleus, "free_fbxo25", U)
pair = cell.stock(nucleus, "cpx_7965_skp1_cul1_rbx1_fbxo25", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_7965_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=right).named("cpx_7965_free_chain_access"),
    synthesis(right, 0.02 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.25 * U,
    pair: 0 * U,
}
