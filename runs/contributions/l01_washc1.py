"""CPX-1163, PMIDs 20498093 and 23721880. Replace preassembled
variant input with matched WASHC1 and WASHC2C/3/4/5 sets for this
comparison. Count one functional set each in closed and exposed
forms, leaving molecular copies unresolved. Vary FAM21C and compare
Commander-limited recycling and Arp2/3 use at fixed WASHC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l01_wash import WashExposure, WashRecruitment
from runs.contributions.l08_commander import mobile, localized
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WashCompletion(Component):
    source = (
        "Assume rapid endosomal targeting after stable assembly under "
        "permissive retromer. Match l08_commander 1 T unit recruitment "
        "through accessible FAM21 in either state. Use the common "
        "Commander release route. Assume 1 T unit assembly."
    )
    first: Stock = reads_amount(U)
    fam: Stock = reads_amount(U)
    rest: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    targeting = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * first * fam * rest,
                     per_cycle=[move(1, first, closed), spend(1, fam), spend(1, rest)])
    recruit = flow(source=mobile, target=localized,
                   rate=targeting * (closed + exposed) * mobile, publish_total=True)


first, fam, rest, closed, exposed = (
    cell.stock(cytosol, name, U) for name in (
        "available_washc1", "available_washc2c", "washc3_4_5_sets",
        "cpx1163_closed", "cpx1163_exposed",
    )
)
parts: tuple[Component, ...] = (
    WashCompletion(first=first, fam=fam, rest=rest, closed=closed, exposed=exposed,
                   mobile=mobile, localized=localized),
    Access(pool=mobile).named("commander_variant_access"),
    # Borrow CPX-1168 exposure and recruitment scales for equal variant input.
    WashExposure(closed=closed, exposed=exposed).named("washc1_exposure"),
    WashRecruitment(exposed=exposed, filament=filament, free=arp.free,
                    bound=arp.bound).named("washc1_recruitment"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, fam, rest, closed, exposed)}
