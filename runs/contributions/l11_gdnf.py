"""Conditional GDNF pulse to neuronal ERK2 and TH1 Ser31.
Compare DDC substrate and SYN1 marking at fixed TrkB drive. Count
one ligand dimer, two GFR-alpha1 and two RET per complete complex.
Activated receptor retains two representative phosphates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syn1 import raf, substrate, mek1
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RetRelay(Component):
    source = (
        "PMC6760901 GDNF:GFR-alpha1:RET 2:2:2 assembly. PMID 11713247 "
        "RET Tyr1062 supports neuronal ERK response. PMID 14570886 "
        "GDNF increases ERK-dependent TH Ser31 phosphorylation in "
        "human neuroblastoma and rat neurons. Select ERK arm only. "
        "Assume cooperative pair recruitment at unit-input rates, dense "
        "membrane, stable ligation through this pulse. Count Y1062 on "
        "each RET, other sites implicit. Borrow TrkB neuronal RAF pool "
        "and 0.5 U midpoint for rapid adaptor/Ras recruitment, dual "
        "MEK1 transfer at unit rate. Existing ERK2 and TH routes follow."
    )
    ligand: Stock = reads_amount(U)
    coreceptor: Stock = reads_amount(U)
    ret: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    signaling: Stock = reads_amount(U)
    raf: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    auto = parameter(0.5 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * ligand * coreceptor * coreceptor,
                 per_cycle=[move(1, ligand, loaded), spend(2, coreceptor)])
    join = cycle(rate=capture * loaded * ret * ret,
                 per_cycle=[move(1, loaded, assembled), spend(2, ret)])
    activate = cycle(rate=auto * assembled * atp,
                     per_cycle=[move(1, assembled, signaling), move(2, atp, adp)], publish_extent=True)
    relay = cycle(rate=transfer * raf * inactive * atp * signaling / (0.5 * U + signaling),
                  per_cycle=[move(1, inactive, active), move(2, atp, adp)], publish_extent=True)


ligand, coreceptor, ret, loaded, assembled, signaling = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "outside_gdnf_dimer", "surface_gfra1", "surface_ret", "gdnf_two_gfra1",
        "gdnf_gfra1_ret", "gdnf_gfra1_ret_two_py1062",
    )
)
parts: tuple[Component, ...] = (
    RetRelay(ligand=ligand, coreceptor=coreceptor, ret=ret, loaded=loaded, assembled=assembled,
             signaling=signaling, raf=raf, inactive=substrate, active=mek1, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
