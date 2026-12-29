"""R-HSA-6810357, PMIDs 7543090 and 2660081. Use aggregation
of decorated keratin filaments into macrofibrils as the mechanism.
Select DSC2 contacts in the existing differentiating epidermal
cohort. Exclude subsequent covalent envelope assembly. At fixed
filaggrin compare POF1B capture and keratin return across seed rates.

Each core retains two decorated contacts, each additional unit one.
Add twice cores plus additions to FLG, keratin and plaque balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_flg import decorated
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BundleGrowth(Component):
    source = (
        "Assume a minimal persistent pair with one effective growing "
        "edge per bundle during the pulse. Borrow FLG encounter 1/(U T) "
        "with a half factor for unordered pairs. Assume appended "
        "contacts exchange independently at FLG release scale 0.4/T."
    )
    mobile: Stock = reads_amount(U)
    cores: Stock = reads_amount(U)
    additions: Stock = reads_amount(U)
    seed = parameter(0.5 / (U * T), nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.4 / T, nonnegative=True)
    pair = cycle(rate=seed * mobile * mobile,
                 per_cycle=[spend(2, mobile), form(1, cores)], publish_extent=True)
    extend = cycle(rate=on * mobile * cores, per_cycle=[move(1, mobile, additions)], publish_extent=True)
    shed = cycle(rate=off * additions, per_cycle=[move(1, additions, mobile)])


cores = cell.stock(cytosol, "flg_dsc2_keratin_pair", U)
additions = cell.stock(cytosol, "flg_dsc2_bundle_extensions", U)
parts: tuple[Component, ...] = (
    Access(pool=decorated).named("flg_decorated_access"),
    BundleGrowth(mobile=decorated, cores=cores, additions=additions),
)
start: dict[Stock, Quantity] = {cores: 0 * U, additions: 0 * U}
