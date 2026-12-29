"""Set l11_grk6.reaction.rate to zero to isolate recruited GRK6.
Compare arrestin loading and Commander assembly at equal COMMD3
and varied COMMD8. Count a pair in free scaffold and ternary, kinase
only in ternary. Each ADRB2 transfer consumes one ATP equivalent.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_commd6 import three, eight
from runs.contributions.l11_grk6 import kinase, surface, marked, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CommdRecruitment(SkaPairing):
    source = (
        "Q9NX08 J Exp Med 216:1630 Fig 7 COMMD3/8-dependent GRK6 "
        "recruitment to beta2AR. Assume 1:1 COMMD3/8 distinct from "
        "Commander contacts and one kinase per pair. Borrow Commander "
        "1 T unit encounter and 2 T escape for both reversible steps. "
        "Protect bound kinase from loss, with basal supply in l11_grk6."
    )


class TargetedMark(Component):
    source = (
        "Fig 7 GRK6-dependent S355/356 marking. Condition on stimulated "
        "receptors with prior GRK2 action permissive. Assume recruitment "
        "places kinase at a compatible membrane with the same 0.5/T "
        "unit-input marking as l11_grk6. No extra phosphate assigned."
    )
    local: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * local * receptor * atp,
                 per_cycle=[move(1, receptor, product), move(1, atp, adp)], publish_extent=True)


pair = cell.stock(cytosol, "commd3_8", U)
local = cell.stock(cytosol, "commd3_8_grk6", U)
parts: tuple[Component, ...] = (
    CommdRecruitment(first=three, second=eight, pair=pair).named("commd3_8_pair"),
    CommdRecruitment(first=pair, second=kinase, pair=local).named("commd3_8_dock"),
    *(Access(pool=s).named("commd_signal_" + name) for s, name in (
        (three, "three"), (eight, "eight"), (pair, "pair"), (kinase, "grk6"))),
    TargetedMark(local=local, receptor=surface, product=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {pair: 0 * U, local: 0 * U}
