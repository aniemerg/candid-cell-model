"""R-HSA-9969519. PMID 30471718 distinguishes proximal human
airway DNAH11 arms from distal DNAH9 arms with shared DNAH5.
Use one DNAI1:DNAI2 pair before light recruitment, as for distal assembly. Assume
DNAAF9 packaging and ARL3 release extend to proximal arms, using the
same effective IFT transit in the absence of distance calibration.
Pool delivered forms only at the unresolved outer-arm register.

Vary DNAH11 at fixed DNAH9 and limiting DNAH5. Compare distal versus
proximal unloading extents. Each new arm accounts for one DNAH5
and one accessory set across either route. DNAAF9 and ARL3 remain
together in the existing spent pool following release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_dnaaf9 import DistalTransport, spent
from runs.contributions.l01_pde6d import switch
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cplane import slots
from runs.contributions.l12_dnaaf19 import delivered
from runs.contributions.l12_shulin import accessory, h5, shulin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProximalPairing(Component):
    source = __doc__
    common: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    packed: Stock = reads_amount(U)
    # Match distal completion and packaging. l12_shulin already
    # assigns the shared 2/T DNAAF9 access ceiling.
    limit = parameter(2 / T, nonnegative=True)
    hc_access = share(common, capacity=limit * common, grant=proportional)
    ic_access = share(matched, capacity=limit * matched, grant=proportional)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    clamp = parameter(1 / (U * T), nonnegative=True)
    combine = cycle(rate=pairing * common * proximal * matched,
                    per_cycle=[move(1, proximal, core), spend(1, common), spend(1, matched)],
                    publish_extent=True)
    lock = cycle(rate=clamp * arm * chaperone, per_cycle=[move(1, arm, packed), spend(1, chaperone)])


class ProximalTransport(DistalTransport):
    source = "Borrow distal 2 T transport and 1 T release at unit ARL3-GTP."


h11 = cell.stock(cytosol, "folded_dnah11", U)
core = cell.stock(cytosol, "proximal_outer_arm_core", U)
arm = cell.stock(cytosol, "proximal_outer_arm", U)
packed = cell.stock(cytosol, "proximal_outer_arm_dnaaf9", U)
train = cell.stock(cilium, "proximal_outer_arm_dnaaf9_on_ift", U)
arrived = cell.stock(cilium, "proximal_outer_arm_dnaaf9", U)
parts: tuple[Component, ...] = (
    ProximalPairing(common=h5, proximal=h11, matched=accessory, core=core, arm=arm, chaperone=shulin, packed=packed),
    ProximalTransport(packed=packed, arrived=arrived, arl3=switch, spent=spent, available=delivered,
                      kinesin=motor, slot=slots, train=train, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (h11, core, arm, packed, train, arrived)}
