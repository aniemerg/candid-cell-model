"""Move packaged distal arms into a growing motile cilium.

Compare DNAAF19 register use with and without competing ARL3 cargo.
Supply l12_shulin chains instead of preloading delivered arms. Count
one arm across cytosolic, train-bound, arrived, delivered and installed states.
Each spent complex retains DNAAF9 and one GTP-bound ARL3 until recycling
beyond this pulse. ATP demand of installed motors remains in l12_spokes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pde6d import switch
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_dnaaf19 import delivered
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DistalTransport(Component):
    source = (
        "R-HSA-9993604, doi:10.1038/s41594-025-01680-9. Human airway "
        "DNAAF9 interacts with outer arm subunits, IFT and ARL3. Apply "
        "the nonhuman Shulin displacement mechanism as a hypothesis. "
        "R-HSA-9993629. Assume one chaperone per distal arm. Split "
        "2 T mean transit into capture and passage as in l01_dnah7 "
        "at unit inputs, one ATP budget and rapid return of KIF3 and "
        "launch slot. Assume 1 T unloading at unit ARL3-GTP as for PDE6D. "
        "Assume final docking follows chaperone release."
    )
    packed: Stock = reads_amount(U)
    kinesin: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    train: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    arl3: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    launch = cycle(rate=capture * packed * kinesin * slot,
                   per_cycle=[move(1, packed, train), spend(1, kinesin), spend(1, slot)])
    enter = cycle(rate=transit * train * atp,
                  per_cycle=[move(1, train, arrived), form(1, kinesin), form(1, slot),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)
    unload = cycle(
        rate=release * arrived * arl3,
        per_cycle=[spend(1, arrived), spend(1, arl3), form(1, spent), form(1, available)],
        publish_extent=True,
    )


packed = cell.stock(cytosol, "distal_outer_arm_dnaaf9", U)
arrived = cell.stock(cilium, "distal_outer_arm_dnaaf9", U)
spent = cell.stock(cilium, "arl3_gtp_dnaaf9", U)
train = cell.stock(cilium, "distal_outer_arm_dnaaf9_on_ift", U)
route = DistalTransport(packed=packed, arrived=arrived, arl3=switch, spent=spent, available=delivered,
                        kinesin=motor, slot=slots, train=train, atp=atp_c, adp=adp_c, pi=phosphate_c)
# l02_daw1_ift46 launches the same packaged arms on an adapted slot,
# so the packed pool is allocated between the two routes.
parts: tuple[Component, ...] = (route, Access(pool=packed).named("distal_outer_arm_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (packed, train, arrived, spent)}
