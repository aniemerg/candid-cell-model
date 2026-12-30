"""PTPN12 competes with adhesion assembly for mobile phospho-BCAR1.

PMID 8887669, human cell lysate dephosphorylation and substrate trapping.
RHEA:10684. Represent one exposed phosphotyrosine controlling CRK docking.
Assume protection while assembled and no rephosphorylation in the pulse.
Sum mobile phospho, mobile dephospho and local Cas for protein balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_cas import cas
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CasDephosphorylation(Component):
    source = (
        "Assume dilute substrate kinetics matching CasRecruitment displacement "
        "hazard 0.5/T at one active PTPN12 unit. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    reset = cycle(
        rate=activity * enzyme * mobile,
        per_cycle=[move(1, mobile, bare), form(1, pi)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_ptpn12", U)
bare = cell.stock(cytosol, "mobile_dephospho_bcar1", U)
parts: tuple[Component, ...] = (
    CasDephosphorylation(enzyme=active, mobile=cas, bare=bare, pi=phosphate_c),
    Access(pool=cas).named("mobile_phospho_cas_access"),
    synthesis(active, 0 * U / T, source="Optional PTPN12 pulse, preserving baseline redistribution."),
    degradation(active, 0.1 / T, source="Assume mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bare: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ptpn12 = measured_lifetime("PTPN12", active)
parts = life_ptpn12.renew(parts)
start.update(life_ptpn12.start)
