'Human Complex Portal CPX-2777, complex-9606.tsv line 2389. CRL4-CDT2 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DTL Q9NZJ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16861906, 19332548, 34068957.'

# One intact DDB1 and DTL pair may recruit CUL4B and RBX1 instead of CUL4A and RBX1. Both
# compete for the pair from CPX-2795. This scaffold also supports the nuclear CRBN complex.
# Release restores the pair and the preactivated scaffold.
# Human GO annotation 726636 GO:0005634 IDA PMID 17106265 (2026-05-21) motivates a nuclear DTL
# fraction. Cytosolic distribution, assembly order, client selection and substrate transfer
# remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 6.67 T mean time scale before competing draws.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_2795 import pair as left
from runs.contributions.l09_crbn import cul4b as right
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-2777, complex-9606.tsv line 2389. CRL4-CDT2 E3 ubiquitin ligase complex, CUL4B variant. RBX1 P62877 x1, CUL4B Q13620 x1, DDB1 Q16531 x1, DTL Q9NZJ0 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 16861906, 19332548, 34068957. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.8 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2777_ddb1_dtl_cul4b_rbx1", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2777_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_2777_tetramer_access"),
    degradation(pair, 0.02 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
