'Human Complex Portal CPX-2832, complex-9606.tsv line 2415. SCF E3 ubiquitin ligase complex, KDM2B variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, KDM2B Q8NHM5 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 11961546, 15520277, 33234069, 33692209.'

# Assume a nuclear KDM2B cohort, motivated by the long chromatin-active KDM2B isoform. Each
# assembled unit contains one KDM2B and a competent SKP1, CUL1 and RBX1 core, retaining its
# activation state. Only assembly is resolved. Long KDM2B in the SCF complex is unavailable for
# K36 demethylation and the BCORL1 reader. Isoform choice is assumed.
# A core held here cannot simultaneously bind KDM2A or FBXL14. Reversible exchange uses the
# same nuclear supply. Client selection and transfer chemistry remain unresolved.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 20 T mean time scale before competing draws.
# Intact tetramer retirement removes all four chain equivalents and the associated activation
# state together.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_k36_cycle import long_form as right
from runs.contributions.l09_kdm2a import core as left
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Assembly(Component):
    source = 'Human Complex Portal CPX-2832, complex-9606.tsv line 2415. SCF E3 ubiquitin ligase complex, KDM2B variant. RBX1 P62877 x1, SKP1 P63208 x1, CUL1 Q13616 x1, KDM2B Q8NHM5 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 11961546, 15520277, 33234069, 33692209. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.2 / (U * T), nonnegative=True)
    off_rate = parameter(0.05 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2832_skp1_cul1_rbx1_kdm2b", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2832_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_2832_tetramer_access"),
    degradation(pair, 0.01 / T,
                source="Assume loss of one intact nuclear ligase and its activation state."),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
