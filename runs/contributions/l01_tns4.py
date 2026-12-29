"""Alternative beta1 tail occupancy by TNS3 and TNS4.

Q8IZW8 and PMID 17643115 support competition for the beta1 tail in
mammary cells. TNS4 lacks the TNS3 actin-binding region. Resolve
exchange via free tails, with polymer proximity needed only for the
actin-linked TNS3 contact. No expression switch or movement inferred.

Compare talin occupancy and ARF5-dependent uptake across TNS4 inputs
at fixed polymer. Both bound forms retain one beta1 tail. Count one
tensin of the appropriate type per occupied unit. Follow the existing
talin approximation of nondepleting actin contacts over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TensinContact(Component):
    source = (
        "Use equal unit-input capture and 2 T residence from the "
        "talin contact model. Assume exclusive effective occupancy "
        "of the shared tail cohort. KRIT1 owns the free tail budget."
    )
    mobile: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    anchor = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    attach = cycle(rate=anchor * mobile * actin * long,
                   per_cycle=[move(1, mobile, linked), spend(1, long)], publish_extent=True)
    detach = cycle(rate=off * linked, per_cycle=[move(1, linked, mobile), form(1, long)])
    engage = cycle(rate=capture * mobile * short,
                   per_cycle=[move(1, mobile, capped), spend(1, short)], publish_extent=True)
    release = cycle(rate=off * capped, per_cycle=[move(1, capped, mobile), form(1, short)])


tns3, tns4, linked, capped = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_tns3", "mobile_tns4", "beta1_tns3_actin_contact", "beta1_tns4",
    )
)
parts: tuple[Component, ...] = (
    TensinContact(mobile=tail, actin=filament, long=tns3, short=tns4, linked=linked, capped=capped),
    # One policy for mobile TNS3. l12_dlc1_tns3 also draws on it.
    Access(pool=tns3).named("mobile_tns3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tns3, tns4, linked, capped)}
