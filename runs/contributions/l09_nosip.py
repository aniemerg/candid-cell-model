"""Q9Y314, PMID 25546391. UbcH5c supports monoubiquitination of
the catalytic PP2A subunit in vitro. Loss of NOSIP increased activity
in mouse cells. Apply conditionally to assembled nuclear B56-alpha
PP2A. Assume masking of MYC-directed activity until mark removal,
with no proteasomal targeting. Holoenzyme remains assembled.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_b56a import holo
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2a import RAD6Charging, e1, ubiquitin, atp_c, amp, ppi
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class UbcH5cCharging(RAD6Charging):
    source = "Borrow nuclear RAD6A 1 T effective UBA1 transfer at unit inputs for UBE2D3."


class PP2AMarking(Component):
    source = (
        "Assume 1 T transfer at unit ligase and charged E2. Represent "
        "unknown deubiquitinase activity by first-order recovery over "
        "2 T, faster than unmodified holoenzyme loss. Return ubiquitin "
        "to the same rapidly exchanging pool as used in charging."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    masked: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=transfer * ligase * donor * active,
                 per_cycle=[move(1, active, masked), move(1, donor, discharged)])
    recover = cycle(rate=reset * masked,
                    per_cycle=[move(1, masked, active), form(1, ub)])


ligase = cell.stock(nucleus, "active_nosip", U)
idle = cell.stock(nucleus, "free_ube2d3", U)
loaded = cell.stock(nucleus, "charged_ube2d3", U)
masked = cell.stock(nucleus, "monoub_pp2a_c_b56a", U)
parts: tuple[Component, ...] = (
    UbcH5cCharging(e1=e1, free=idle, ub=ubiquitin, atp=atp_c, charged=loaded, amp=amp, ppi=ppi),
    PP2AMarking(ligase=ligase, donor=loaded, discharged=idle, active=holo, masked=masked, ub=ubiquitin),
    Access(pool=idle).named("nuclear_ube2d3_access"),
    # Loss here and export in l11_nosip_nos3 both draw on the nuclear ligase.
    Access(pool=ligase).named("nuclear_nosip_access"),
    *(synthesis(s, 0 * U / T, source="Optional nuclear pulse without replenishment.")
      for s in (idle, ligase)),
    *(degradation(s, 0.1 / T, source="Borrow free nuclear UBE2D1 lifetime of 10 T.")
      for s in (idle, ligase)),
)
start: dict[Stock, Quantity] = {ligase: 0 * U, idle: 0 * U, loaded: 0 * U, masked: 0 * U}
