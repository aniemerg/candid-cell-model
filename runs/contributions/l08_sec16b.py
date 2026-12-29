"""Reversible SEC16B localization limits one surface-directed cargo cohort.

Q96JE7 GO:0070971 and GO:0006888 (row 896158, IBA). PMID 21768384
distinguishes SEC16B exit site localization and PEX16 export. PMC9976576
implicates intestinal Sec16b in mouse lipoprotein trafficking. Neither
identifies the existing generic cargo. Test partial dependence, leaving
other COPII clients and the BET1 fusion machinery unchanged.

O15027. PMID 19638414 places human Sec16A at transitional ER and
supports SEC13 binding. Represent an optional additional cohort beyond
basal exit capacity. Assume one accessible SEC13 site per scaffold.
Bound SEC13 cannot simultaneously join a COPII edge or pore Y complex.
Additional cargo support is a hypothesis, not a measured binding effect.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, spend, parameter, proportional, reads_amount, share
from runs.contributions.l08_sec13 import sec13
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExitScaffold(Component):
    source = (
        "Assume abundant exit sites and reversible enrichment as for "
        "mammalian Sec16 in PMC1761133. Other organizers are "
        "implicit in a residual route. Do not route peroxins via Golgi."
    )
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    sec16a: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    # At 1 U total with equal hazards assume half localized. The resulting
    # 0.9/T ceiling matches l11_copii capture at unit free coat. Remaining
    # half-capacity without SEC16B is a sensitivity assumption.
    dock = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    residual = parameter(0.45 / T, nonnegative=True)
    support = parameter(0.9 / (U * T), nonnegative=True)
    # Assume the same unit residence and per-site support as SEC16B.
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * sec16a * partner,
                     per_cycle=[move(1, sec16a, occupied), spend(1, partner)], publish_extent=True)
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, sec16a), form(1, partner)])
    enrich = flow(source=mobile, target=localized, rate=dock * mobile)
    depart = flow(source=localized, target=mobile, rate=release * localized)
    access = share(cargo, capacity=(residual + support * (localized + occupied)) * cargo, grant=proportional)


mobile = cell.stock(cytosol, "mobile_sec16b", U)
localized = cell.stock(cytosol, "exit_site_sec16b", U)
sec16a = cell.stock(cytosol, "exit_site_sec16a", U)
occupied = cell.stock(cytosol, "exit_site_sec16a_sec13", U)
scaffold = ExitScaffold(sec16a=sec16a, partner=sec13, occupied=occupied,
                        mobile=mobile, localized=localized, cargo=er)
parts: tuple[Component, ...] = (
    scaffold,
    # SEC13 binding here and departure in l09_sar1a_sec16a both spend exit-site SEC16A.
    Access(pool=sec16a).named("exit_site_sec16a_access"),
)
# Compare with all scaffold mobile and docking disabled. The sum is fixed
# over the short pulse. Outbound cargo waits for existing BET1 capacity.
start: dict[Stock, Quantity] = {sec16a: 0 * U, occupied: 0 * U, mobile: 0.5 * U, localized: 0.5 * U}
