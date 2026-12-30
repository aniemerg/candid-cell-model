"""A9QM74, PMID 36647821. Restrict the RSL1D1 cohort to a maternal
KPNA7 context. PMID 20701745 supports importin beta recognition.
Use full cargo evidence here instead of inferring full-length cargo
traffic from recognition of a localization peptide.

Reuse KPNA6's sequential adapter model with one RSL1D1 per carrier.
Borrow the synthetic 1 T unit-input rates without assigning relative
affinity from domain assays. Loaded particles withhold KPNB1 from
other import adapters. Nuclear delivery converts one free Ran-GTP
to the same KPNB1 complex as KPNA1. No adapter reuse during the pulse.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l06_parp16 import target
from runs.contributions.l08_kpna1 import complexed
from runs.contributions.l08_kpna6 import KeapImport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


adapter, cargo, pair, loaded = (
    cell.stock(cytosol, name, U) for name in
    ("kpna7", "rsl1d1", "kpna7_rsl1d1", "kpnb1_kpna7_rsl1d1")
)
inside = cell.stock(nucleus, "nuclear_kpna7", U)
delivered = cell.stock(nucleus, "nuclear_rsl1d1", U)
route = KeapImport(adapter=adapter, cargo=cargo, pair=pair, beta=target, loaded=loaded,
                   ran=ran_gtp, complexed=complexed, inside=inside, delivered=delivered
                   ).named("kpna7_rsl1d1_import")
parts: tuple[Component, ...] = (route,)
# Count pair and loaded in both adapter and cargo balances.
start: dict[Stock, Quantity] = {s: 0 * U for s in (adapter, cargo, pair, loaded, inside, delivered)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=adapter).named("bl_l08_kpna7_adapter_access"),
    SharedDemand(pool=cargo).named("bl_l08_kpna7_cargo_access"),
)
