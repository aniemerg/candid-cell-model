'Human Complex Portal CPX-8927, complex-9606.tsv line 1540. CRL3 E3 ubiquitin ligase complex, KBTBD4 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KBTBD4 Q9NVX7 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37628845.'

# Assume an assembly-competent KBTBD4 cohort in the nucleus, motivated by the reported
# association of KBTBD4 with corepressor proteins. Resolve homodimer formation before
# association with a two-arm unit, following the paired scaffold convention in l09_spop. The
# assembly order and compartment are provisional.
# An occupied two-arm unit leaves the supply shared with SPOP and cannot exchange compartments
# until release. The biochemical fate of any client is unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The left input already contains two CUL3 and two RBX1 copies. Two free receptor chains form
# the dimer. Count identical encounters once. The dimer and one paired scaffold form a
# six-chain complex.
# Dissociation returns one paired scaffold and the free dimer.
# Free KBTBD4 starts at 0.5 U. Its assumed 0.02/T loss gives a free mean lifetime of 50 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import core_n as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-8927, complex-9606.tsv line 1540. CRL3 E3 ubiquitin ligase complex, KBTBD4 variant. RBX1 P62877 x2, CUL3 Q13618 x2, KBTBD4 Q9NVX7 x2. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 37628845. Assumed exchange kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    pair_rate = parameter(0.5 / (U * T), nonnegative=True)
    split_rate = parameter(0.1 / T, nonnegative=True)
    recruitment = parameter(0.2 / (U * T), nonnegative=True)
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


right = cell.stock(nucleus, "free_kbtbd4", U)
pair = cell.stock(nucleus, "cpx_8927_receptor_dimer", U)
hexamer = cell.stock(nucleus, "cpx_8927_crl3_hexamer", U)
route = Assembly(
    left=left, right=right, pair=pair, hexamer=hexamer,
).named("cpx_8927_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_8927_dimer_access"),
    Access(pool=right).named("cpx_8927_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.02 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
    hexamer: 0 * U,
}
