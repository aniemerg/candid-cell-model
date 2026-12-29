"""Striated muscle pulse. PMID 12507422 supports telethonin binding.
doi:10.1152/ajpheart.00562.2021 summarizes Z-line CSRP3 contacts
including calcineurin. Compare MYOZ3 recruitment across full-length
CSRP3 inputs where coexpressed. Both docked pools and both ternary
pools retain telethonin. Only ternary pools retain calcineurin.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_myoz3 import ZDiscRecruitment, sites, calcineurin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleLimRecruitment(ZDiscRecruitment):
    source = (
        "Assume overlapping telethonin capacity and one calcineurin "
        "binding unit per localized CSRP3. This ordering and concurrent "
        "binding are hypotheses. Borrow MYOZ3 1 T encounters at unit "
        "partners and 2 T residence. No catalytic activation inferred."
    )


free, docked, joint = (
    cell.stock(cytosol, name, U) for name in ("mobile_csrp3", "tcap_csrp3", "tcap_csrp3_ppp3ca")
)
parts: tuple[Component, ...] = (
    MuscleLimRecruitment(mobile=free, sites=sites, docked=docked, calcineurin=calcineurin, joint=joint),
    Access(pool=sites).named("telethonin_access"),
    Access(pool=calcineurin).named("z_disc_calcineurin_access"),
    Access(pool=free).named("csrp3_mobile_access"),
    Access(pool=docked).named("csrp3_docked_access"),
    synthesis(free, 0 * U / T, source="Optional full length muscle LIM protein supply."),
    degradation(free, 0.1 / T, source="Borrow 10 T unbound MYOZ3 lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U, joint: 0 * U}
