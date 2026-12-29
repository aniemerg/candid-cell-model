"""Supply ciliary PI(4,5)P2 alongside the l11_tulp3 receptor pulse.

TULP3 in retained sites is unavailable for further receptor loading. Count
one lipid and one adaptor there. Free PIP2 + retained + PI4P is conserved.
Free phosphate equilibrates with cytosol, no other ciliary lipid transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_tulp3 import free
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CiliaryRetention(Component):
    source = (
        "Q9NRR6 row 710253 EXP and RHEA:22764. Developmental Cell "
        "S1534580715004232, neural stem cell ciliary lipid distribution "
        "and TULP3 accumulation support preferential PI(4,5)P2 retention. "
        "Assume one exposed lipid per captured adaptor, sheltered until "
        "release. Pool access to ciliary membrane with binding. Use 1 T "
        "loading and 2 T residence as in l11_tulp3, 1 T hydrolysis at "
        "unit enzyme, proportional access for two unit demands."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    adaptor_access = share(mobile, capacity=capacity * mobile, grant=proportional)
    lipid_access = share(lipid, capacity=capacity * lipid, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    remove = cycle(rate=activity * enzyme * lipid,
                   per_cycle=[spend(1, lipid), form(1, product), form(1, phosphate)], publish_extent=True)
    retain = cycle(rate=capture * lipid * mobile,
                   per_cycle=[spend(1, lipid), spend(1, mobile), form(1, bound)])
    release = cycle(rate=off * bound,
                    per_cycle=[spend(1, bound), form(1, lipid), form(1, mobile)])


active = cell.stock(cilium, "active_inpp5e", U)
pip2 = cell.stock(cilium, "pi_4_5_p2", U)
pi4p = cell.stock(cilium, "pi_4_p", U)
retained = cell.stock(cilium, "tulp3_pip2", U)
retention = CiliaryRetention(enzyme=active, lipid=pip2, product=pi4p, phosphate=phosphate_c,
                             mobile=free, bound=retained)
parts: tuple[Component, ...] = (
    retention,
    synthesis(active, 0.05 * U / T, source="Assume net ciliary delivery balancing 1 U active enzyme."),
    degradation(active, 0.05 / T, source="Assume slow retirement over 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, pip2: 0 * U, pi4p: 0 * U, retained: 0 * U}
