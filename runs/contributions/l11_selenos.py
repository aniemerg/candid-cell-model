"""Compare RNF103 and TMUB2 extraction as SELENOS redistributes VCP.
Count one motor in docked and one in downstream engaged. Only docked
holds full-length SELENOS. The KLHDC1 truncation remains separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_rnf103 import tagged, engaged, motor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class VcpDock(SkaPairing):
    source = (
        "Q9BQE4 PMID 24700463 HEK293 and mouse neuroblastoma SELENOS "
        "recruitment of p97 to ER. Assume one available membrane site "
        "captures one assembled UFD1/NPL4 motor at the extraction scale "
        "1/(U T), mean residence 2 T. No change to intrinsic ATPase."
    )


class DerlinTransfer(Component):
    source = (
        "PMID 18675248 RNF103 association with Derlin-1 and VCP. "
        "Test local availability of SELENOS-bound motors to this "
        "Derlin client cohort. Borrow the existing direct capture "
        "1/(U T), release SELENOS at handoff, retain client and "
        "motor until l09_rnf103 ATP-dependent extraction."
    )
    docked: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=contact * docked * client,
                 per_cycle=[move(1, client, engaged), spend(1, docked), form(1, site)],
                 publish_extent=True)


free = cell.stock(cytosol, "er_full_length_selenos", U)
bound = cell.stock(cytosol, "er_selenos_vcp_motor", U)
parts: tuple[Component, ...] = (
    VcpDock(first=free, second=motor, pair=bound),
    DerlinTransfer(docked=bound, site=free, client=tagged, engaged=engaged),
    Access(pool=bound).named("selenos_docked_access"),
    Access(pool=tagged).named("rnf103_tagged_access"),
    Access(pool=free).named("selenos_free_access"),
    synthesis(free, 0 * U / T, source="Optional full-length ER SELENOS."),
    degradation(free, 0.1 / T, source="Borrow RNF103 10 T lifetime for free sites."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
