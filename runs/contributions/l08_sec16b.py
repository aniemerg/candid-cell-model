"""Reversible SEC16B localization limits one surface-directed cargo cohort.

Q96JE7 GO:0070971 and GO:0006888 (row 896158, IBA). PMID 21768384
distinguishes SEC16B exit site localization and PEX16 export. PMC9976576
implicates intestinal Sec16b in mouse lipoprotein trafficking. Neither
identifies the existing generic cargo. Test partial dependence, leaving
other COPII clients and the BET1 fusion machinery unchanged.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l11_copii import er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExitScaffold(Component):
    source = (
        "Assume abundant exit sites and reversible enrichment as for "
        "mammalian Sec16 in PMC1761133. SEC16A and other organizers are "
        "implicit in a residual route. Do not route peroxins via Golgi."
    )
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    # At 1 U total with equal hazards assume half localized. The resulting
    # 0.9/T ceiling matches l11_copii capture at unit free coat. Remaining
    # half-capacity without SEC16B is a sensitivity assumption.
    dock = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    residual = parameter(0.45 / T, nonnegative=True)
    support = parameter(0.9 / (U * T), nonnegative=True)
    enrich = flow(source=mobile, target=localized, rate=dock * mobile)
    depart = flow(source=localized, target=mobile, rate=release * localized)
    access = share(cargo, capacity=(residual + support * localized) * cargo, grant=proportional)


mobile = cell.stock(cytosol, "mobile_sec16b", U)
localized = cell.stock(cytosol, "exit_site_sec16b", U)
scaffold = ExitScaffold(mobile=mobile, localized=localized, cargo=er)
parts: tuple[Component, ...] = (scaffold,)
# Compare with all scaffold mobile and docking disabled. The sum is fixed
# over the short pulse. Outbound cargo waits for existing BET1 capacity.
start: dict[Stock, Quantity] = {mobile: 0.5 * U, localized: 0.5 * U}
