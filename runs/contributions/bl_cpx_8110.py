'Human Complex Portal CPX-8110, complex-9606.tsv line 1278. CRL3 E3 ubiquitin ligase complex, KLHL21 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KLHL21 Q9UJP4 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 27641145, 35580799, 24959344, 29249570, 19995937.'

# Assume an assembly-competent KLHL21 cohort in the cytosol, motivated by the
# microtubule-associated role suggested for KLHL21. Resolve homodimer formation before
# association with a two-arm unit, following the paired scaffold convention in l09_spop. The
# assembly order and compartment are provisional.
# An occupied two-arm unit leaves the supply shared with KLHL5 and cannot exchange compartments
# until release. The biochemical fate of any client is unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The left input already contains two CUL3 and two RBX1 copies. Two free receptor chains form
# the dimer. Count identical encounters once. The dimer and one paired scaffold form a
# six-chain complex.
# Dissociation returns one paired scaffold and the free dimer.
# Free KLHL21 starts at 0.2 U. Its assumed 0.01/T loss gives a free mean lifetime of 100 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import core_c as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-8110, complex-9606.tsv line 1278. CRL3 E3 ubiquitin ligase complex, KLHL21 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KLHL21 Q9UJP4 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 27641145, 35580799, 24959344, 29249570, 19995937. Assumed exchange kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    pair_rate = parameter(0.5 / (U * T), nonnegative=True)
    split_rate = parameter(0.1 / T, nonnegative=True)
    recruitment = parameter(0.25 / (U * T), nonnegative=True)
    dimerize = cycle(
        rate=pair_rate * right * right / 2,
        per_cycle=[spend(2, right), form(1, pair)], publish_extent=True,
    )
    separate = cycle(
        rate=split_rate * pair,
        per_cycle=[spend(1, pair), form(2, right)], publish_extent=True,
    )
    assemble = cycle(
        rate=recruitment * pair * left,
        per_cycle=[spend(1, pair), spend(1, left), form(1, hexamer)], publish_extent=True,
    )
    release = parameter(0.05 / T, nonnegative=True)
    disengage = cycle(
        rate=release * hexamer,
        per_cycle=[spend(1, hexamer), form(1, pair), form(1, left)], publish_extent=True,
    )


right = cell.stock(cytosol, "free_klhl21", U)
pair = cell.stock(cytosol, "cpx_8110_receptor_dimer", U)
hexamer = cell.stock(cytosol, "cpx_8110_crl3_hexamer", U)
route = Assembly(
    left=left, right=right, pair=pair, hexamer=hexamer,
).named("cpx_8110_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_8110_dimer_access"),
    Access(pool=right).named("cpx_8110_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.01 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.2 * U,
    pair: 0 * U,
    hexamer: 0 * U,
}
