"""P41587, PMID 8933357 and 35477937 support VIP and PACAP27
activation of human VPAC2, with VIP more potent. Represent that
ordering by assumed 2-fold slower effective PACAP27 association at
VPAC2 only. Potency does not determine a binding rate. Use P32241
for the overlapping VPAC1 VIP response. PAC1 retains its existing
PACAP27-only approximation.

Borrow l10_vipr1 unit-input exchange, 1 T residence, and l06_pac1
2/T access. Each occupied receptor retains one peptide during Gs
exchange. Keep surface numbers fixed during the pulse. Only supply
the second receptor in VPAC2-positive scenarios.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l10_vipr1 as first
from runs.contributions.l06_pac1 import PeptideAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PeptideResponse(first.PeptideExchange):
    source = __doc__


vip = cell.stock(cytosol, "extracellular_vip", U)
surface = cell.stock(cytosol, "free_vipr2_surface", U)
vip_first = cell.stock(cytosol, "vip_vipr1_surface", U)
vip_second = cell.stock(cytosol, "vip_vipr2_surface", U)
pacap_second = cell.stock(cytosol, "pacap27_vipr2_surface", U)
parts: tuple[Component, ...] = (
    PeptideAccess(available=vip).named("vip_access"),
    PeptideAccess(available=first.surface).named("vipr1_access"),
    PeptideAccess(available=surface).named("vipr2_access"),
    *(PeptideResponse(ligand=ligand, receptor=receptor, bound=bound, assembled=first.trimer,
                      alpha=first.active, beta_gamma=first.partner, donor=first.gtp,
                      released=first.gdp, association=rate / (U * T)).named(name)
      for ligand, receptor, bound, rate, name in (
          (vip, first.surface, vip_first, 1, "vip_vpac1"),
          (vip, surface, vip_second, 1, "vip_vpac2"),
          (first.pacap, surface, pacap_second, 0.5, "pacap27_vpac2"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vip, surface, vip_first, vip_second, pacap_second)}
