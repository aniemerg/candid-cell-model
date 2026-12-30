'Human Complex Portal CPX-5048, complex-9606.tsv line 470. Ubiquitous AP-1 Adaptor complex, sigma1b variant. AP1G1 O43747 x1, AP1S2 P56377 x1, AP1B1 Q10567 x1, AP1M1 Q9BXS5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17186471, 25387275, 23247405, 10611976.'

# AP1S2 can occupy an AAGAB-held AP1G1. Assume the same order as the AP1S1 route of l05_aagab,
# based on human AP1 assembly (doi 10.1242/jcs.258587). The sigma variant is inferred.
# Does AP1S2 change the fraction of occupied AP1G1 available for AP1S1 and the tetramer supply
# to clavesin binding? Return AAGAB on completion. Assume the finished tetramer joins the
# common AP1A cohort. Its sigma identity is tracked only to the completion extent.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Each intermediate retains the chaperone. Sigma dissociation returns the original chaperone
# complex. Completing the tetramer with one beta and mu pair releases one free chaperone. The
# shared product keeps its existing turnover.
# Assume finite encounter capacity at completion.
# Free AP1S2 starts at 0.8 U. Its assumed 0.04/T loss gives a free mean lifetime of 25 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_aagab import captured as left
from runs.contributions.l05_aagab import half as third
from runs.contributions.l09_clvs1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2a2 import aagab as chaperone
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-5048, complex-9606.tsv line 470. Ubiquitous AP-1 Adaptor complex, sigma1b variant. AP1G1 O43747 x1, AP1S2 P56377 x1, AP1B1 Q10567 x1, AP1M1 Q9BXS5 x1. ECO:0005547(biological system reconstruction evidence based on inference from background scientific knowledge used in manual assertion). Entry references, PMIDs 17186471, 25387275, 23247405, 10611976. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    associate = cycle(
        rate=capture * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    release = parameter(0.06 / T, nonnegative=True)
    unbind = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )
    scale = parameter(0.8 * U, within=(0.05, 5))
    completion = parameter(0.75 / (U * T), nonnegative=True)
    finish = cycle(
        rate=completion * pair * third / (1 + (pair + third) / scale),
        per_cycle=[spend(1, pair), spend(1, third), form(1, adaptor), form(1, chaperone)],
        publish_extent=True,
    )


right = cell.stock(cytosol, "free_ap1s2", U)
pair = cell.stock(cytosol, "cpx_5048_aagab_ap1g1_ap1s2", U)
route = Assembly(
    left=left, right=right, third=third, adaptor=adaptor,
    chaperone=chaperone, pair=pair,
).named("cpx_5048_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_5048_sigma_intermediate_access"),
    Access(pool=right).named("cpx_5048_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.04 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.8 * U,
    pair: 0 * U,
}
