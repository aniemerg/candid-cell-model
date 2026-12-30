'Human Complex Portal CPX-8838, complex-9606.tsv line 1511. SNX2-SNX5 sorting nexin complex. SNX2 O60749 x1, SNX5 Q9Y5X3 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 37089068, 38033809, 37322239.'

# Endosomal SNX2 and SNX5 compete with the SNX2 and SNX6 pair and the SNX1 and SNX5 pair. PMIDs
# 19619496 and 17101778 support alternative nexin combinations in mammalian cells.
# Assume the same optional VPS26B cargo overlap and motor engagement as the SNX1 and SNX5 pair.
# Free SNX2 and SNX5 require a supplied cohort. Only a vacant pair can dissociate.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.5 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 6.67 T mean time scale before competing draws.
# Both carriers retain one SNX2, SNX5, VPS26B and cargo. Only traveling retains dynein and
# dynactin. Borrow l01_snx5 rates and one ATP per completed trip. The motor route returns the
# intact nexin pair.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l12_dctn1 as endosome
from runs.contributions.l01_snx5 import AlternateReturn
from runs.contributions.l01_snx5 import five as right
from runs.contributions.l01b_snx2_snx6 import two as left
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-8838, complex-9606.tsv line 1511. SNX2-SNX5 sorting nexin complex. SNX2 O60749 x1, SNX5 Q9Y5X3 x1. ECO:0005546(biological system reconstruction evidence based on paralogy evidence used in manual assertion). Entry references, PMIDs 37089068, 38033809, 37322239. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.15 / T, nonnegative=True)
    scale = parameter(0.5 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


carrier = cell.stock(cytosol, "cpx_8838_snx2_snx5_vps26b_carrier", U)
traveling = cell.stock(cytosol, "cpx_8838_snx2_snx5_vps26b_traveling", U)
pair = cell.stock(cytosol, "cpx_8838_snx2_snx5", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_8838_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_8838_sorter_access"),
    Access(pool=carrier).named("cpx_8838_carrier_access"),
    AlternateReturn(selected=endosome.held, nexin=pair, carrier=carrier, motor=endosome.dynein,
                    scaffold=endosome.dynactin, traveling=traveling, lattice=endosome.polymer,
                    coat=endosome.free, ready=endosome.mobile, atp=endosome.atp_c, adp=endosome.adp_c,
                    pi=endosome.phosphate_c).named("cpx_8838_return"),
)
start: dict[Stock, Quantity] = {
    carrier: 0 * U,
    traveling: 0 * U,
    pair: 0 * U,
}
