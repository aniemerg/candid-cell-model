'Human Complex Portal CPX-8261, complex-9606.tsv line 1333. CRL3 E3 ubiquitin ligase complex, KLHL40 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KLHL40 Q2TBA0 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 37432316, 24959344, 29249570, 25940086.'

# Assume an assembly-competent KLHL40 cohort in the cytosol, motivated by free KLHL40 already
# competing for the muscle LMOD3 cohort. Resolve homodimer formation before association with a
# two-arm unit, following the paired scaffold convention in l09_spop. The assembly order and
# compartment are provisional.
# An occupied two-arm unit leaves the supply shared with KLHL5 and cannot exchange compartments
# until release. The biochemical fate of any client is unresolved. Only KLHL40 free of LMOD3
# can enter this alternative. No ligase action on LMOD3 is assumed.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The left input already contains two CUL3 and two RBX1 copies. Two free receptor chains form
# the dimer. Count identical encounters once. The dimer and one paired scaffold form a
# six-chain complex.
# Dissociation returns one paired scaffold and the free dimer.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01b_klhl40_lmod3 import adaptor as right
from runs.contributions.l09_spop import core_c as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-8261, complex-9606.tsv line 1333. CRL3 E3 ubiquitin ligase complex, KLHL40 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KLHL40 Q2TBA0 x2. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 37432316, 24959344, 29249570, 25940086. Assumed exchange kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    pair_rate = parameter(0.5 / (U * T), nonnegative=True)
    split_rate = parameter(0.05 / T, nonnegative=True)
    recruitment = parameter(0.8 / (U * T), nonnegative=True)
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
    release = parameter(0.1 / T, nonnegative=True)
    disengage = cycle(
        rate=release * hexamer,
        per_cycle=[spend(1, hexamer), form(1, pair), form(1, left)], publish_extent=True,
    )


pair = cell.stock(cytosol, "cpx_8261_receptor_dimer", U)
hexamer = cell.stock(cytosol, "cpx_8261_crl3_hexamer", U)
route = Assembly(
    left=left, right=right, pair=pair, hexamer=hexamer,
).named("cpx_8261_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_8261_dimer_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
    hexamer: 0 * U,
}
