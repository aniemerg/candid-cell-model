'Human Complex Portal CPX-1066, complex-9606.tsv line 340. Importin complex, KPNA7 variant. KPNA7 A9QM74 x1, KPNB1 Q14974 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20701745, 26173234, 20818336.'

# Human import adapter KPNA7 associates with importin beta KPNB1. The modeled stock is an empty
# receptor pair on the cytosolic side. Cargo binding order is an assumption.
# How might a vacant KPNA7 pair affect the RSL1D1 cargo-first path in the optional maternal
# context and the free beta receptor available to other adapters? Model only the mobile
# unmodified KPNB1 cohort used by l08_kpna1. No new pore passage, nuclear delivery or adapter
# recycling.
# Assume pair-first capture of l08_kpna7.cargo into l08_kpna7.loaded alongside cargo-first
# capture. Both routes consume the same molecules. The existing import step receives the loaded
# pair.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 20 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_parp16 import target as left
from runs.contributions.l08_kpna7 import adapter as right
from runs.contributions.l08_kpna7 import cargo as cargo
from runs.contributions.l08_kpna7 import loaded as loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Assembly(Component):
    source = 'Human Complex Portal CPX-1066, complex-9606.tsv line 340. Importin complex, KPNA7 variant. KPNA7 A9QM74 x1, KPNB1 Q14974 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 20701745, 26173234, 20818336. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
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
    capture = parameter(0.15 / (U * T), nonnegative=True)
    load = cycle(
        rate=capture * pair * cargo,
        per_cycle=[spend(1, pair), spend(1, cargo), form(1, loaded)], publish_extent=True,
    )


pair = cell.stock(cytosol, "cpx_1066_kpnb1_kpna7", U)
route = Assembly(
    left=left, right=right, pair=pair, cargo=cargo,
    loaded=loaded,
).named("cpx_1066_assembly")
parts: tuple[Component, ...] = (
    route,
    Access(pool=pair).named("cpx_1066_vacant_pair_access"),
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
