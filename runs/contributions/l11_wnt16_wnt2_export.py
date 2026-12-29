"""Secrete ER WNT16 and WNT2 pulses through the shared PORCN and WLS route.

The external WNT16 and WNT2 pools of l06_wnt16 and l06_wnt2 had no
cellular source. At matched ER pulses of either ligand vary WNT3A or
WNT1 load, palmitoleoyl-CoA or ER WLS. Compare WLS occupancy, secreted
ligand and LRP6 priming by each. Each modified chain keeps one C16:1
group and releases one CoA. From capture through the Golgi each holds
one WLS, which returns on release. Count external, receptor-bound and
primed ligand in ligand totals. Do not also add direct extracellular
input in the same comparison. Silent without an ER pulse. Implemented
without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_porcn as er
from runs.contributions.l06_wnt16 import outside as external_wnt16
from runs.contributions.l06_wnt2 import outside as external_wnt2
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SharedWntProcessing(er.WntProcessing):
    source = (
        "R-HSA-3247843 lists WNT16 Q9UBV4 and WNT2 P09544 among the "
        "ligands released from WLS Q5T9L3. PMID 22784633 (measured, "
        "human library of all 19 Wnts): PORCN and WLS are essential "
        "for every Wnt to signal. PMID 20826466 (measured, human "
        "cells): WNT3A binds WLS only after PORCN-dependent Ser209 "
        "acylation. Transfer the WNT3A order, 1:1 stoichiometry and "
        "the borrowed l03_porcn rates to both ligands, assumed: 1 T "
        "transfer and capture at unit inputs and 2 T lumped post-Golgi "
        "release with WLS return. The same paper shows that blocking "
        "vacuolar acidification leaves WNT3A on WLS in cells and at "
        "the plasma membrane. That requirement is not imposed. The "
        "lumped release averages over it, because Golgi exchangeable "
        "protons start empty and no pump feeds them, so a strict "
        "dependence would stop every WNT route by default. PORCN is "
        "read and retained. Palmitoleoyl-CoA, ER WLS and COPII "
        "capacity keep their sharing in l10_palmitoleoyl, "
        "l01_wnt1_export and l03_collagen_iv. Hepatocyte WLS 8.14e3 "
        "copies/cell (PMID 35579278 EV2 Tab3 row 6264) is whole-cell "
        "and not mapped to U."
    )


def _route(label: str, outside: Stock) -> tuple[tuple[Stock, ...], tuple[Component, ...]]:
    bare, modified, ready, loaded, outbound, arrived = states = tuple(
        cell.stock(cytosol, name.format(label), U) for name in (
            "er_{}", "er_palmitoleoyl_{}", "wls_{}", "copii_wls_{}",
            "outbound_wls_{}", "golgi_wls_{}",
        )
    )
    return states, (
        SharedWntProcessing(enzyme=er.active, substrate=bare, donor=er.donor, free=er.coa,
                            modified=modified, escort=er.escort, ready=ready, arrived=arrived,
                            outside=outside).named("l11_" + label + "_processing"),
        Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound,
                arrived=arrived).named("l11_" + label + "_export"),
    )


_wnt16_states, _wnt16_parts = _route("wnt16", external_wnt16)
_wnt2_states, _wnt2_parts = _route("wnt2", external_wnt2)
# Golgi WLS-bound forms. Ligand release with WLS return and the exosome
# diversion of l11b_wnt_exosome_ykt6 both draw on each, so the owner carries
# their one allocation policy, as l03_porcn does for golgi_wls_wnt3a.
golgi_wnt16, golgi_wnt2 = _wnt16_states[5], _wnt2_states[5]
parts: tuple[Component, ...] = _wnt16_parts + _wnt2_parts + (
    Access(pool=golgi_wnt16).named("golgi_wls_wnt16_access"),
    Access(pool=golgi_wnt2).named("golgi_wls_wnt2_access"),
)
# Optional ER pulses. No translation of either ligand exists to reuse.
start: dict[Stock, Quantity] = {s: 0 * U for s in _wnt16_states + _wnt2_states}
# WLS-bound forms awaiting COPII, named for the TMED5 exit gate in l11_tmed5_wnt.
ready_wnt16, ready_wnt2 = _wnt16_states[2], _wnt2_states[2]
