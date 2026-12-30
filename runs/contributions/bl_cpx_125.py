'Human Complex Portal CPX-125, complex-9606.tsv line 46. Sodium:potassium-exchanging ATPase complex, FXYD2 variant. ATP1A1 P05023 x1, ATP1B1 P05026 x1, FXYD2 P54710 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 35803952, 18075585, 25772291, 19542013, 36926029.'

# FXYD2 occupies a preassembled epithelial alpha1 and beta1 pump at the plasma membrane. Use
# the same cytosol-indexed bookkeeping as FXYD3. The entry describes tissue-dependent pump
# modulation without a numerical response for this cohort.
# Each occupied pump is withheld from FXYD3, FXYD4, FXYD5 and FXYD7. Only the bound cohort uses
# the transport cycle here. Bare pumps retain their owner.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# Each retained pump consumes one ATP to move three Na out and two K in, producing ADP and
# phosphate. Borrow alpha1 and beta1 pump activity and ion scales from l08_fxyd3.
# Illustrative 25% increase of the Na midpoint, from 3 to 3.75 U. A sensitivity assumption
# only.
# Free FXYD2 starts at 0.5 U. Its assumed 0.05/T loss gives a free mean lifetime of 20 T.
# Supply combines synthesis, maturation and delivery at 0.05 U/T.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_nak as nak
from runs.contributions.l08_fxyd3 import core as left
from runs.contributions.l08_fxyd7 import Fxyd7Pump
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Assembly(Component):
    source = 'Human Complex Portal CPX-125, complex-9606.tsv line 46. Sodium:potassium-exchanging ATPase complex, FXYD2 variant. ATP1A1 P05023 x1, ATP1B1 P05026 x1, FXYD2 P54710 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 35803952, 18075585, 25772291, 19542013, 36926029. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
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


class FxydTwoPump(Fxyd7Pump):
    source = "Borrow only the pump law. Use epithelial alpha1 and beta1 reference rates."


right = cell.stock(cytosol, "free_fxyd2", U)
pair = cell.stock(cytosol, "cpx_125_epithelial_fxyd2_pump", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_125_assembly")
parts: tuple[Component, ...] = (
    route,
    FxydTwoPump(pump=pair, ni=nak.sodium_in, no=nak.sodium_out,
                ki=nak.potassium_in, ko=nak.potassium_out, atp=nak.atp_c,
                adp=nak.adp_c, pi=nak.phosphate_c, sodium_half=3.75 * U,
                potassium_half=2 * U).named("cpx_125_pump"),
    Access(pool=right).named("cpx_125_free_chain_access"),
    synthesis(right, 0.05 * U / T,
              source="Assumed free-chain input including maturation and localization in U/T."),
    degradation(right, 0.05 / T,
                source="Assumed first-order free-chain loss in 1/T. Bound copies leave this pool."),
)
start: dict[Stock, Quantity] = {
    right: 0.5 * U,
    pair: 0 * U,
}
