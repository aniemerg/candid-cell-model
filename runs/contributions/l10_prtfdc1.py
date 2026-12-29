"""Q9NRG1. At matched PRPS and HPRT1 inputs vary GMP preload.
Compare PRPP available to NAMPT and IMP available to IMPDH1.
Count each ligand free and bound, each protein site once across
four states. Test temporary sequestration without assigning a
direct regulatory effect on HPRT1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_hprt1 import prpp, gmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PurineOccupancy(EffectorBinding):
    source = (
        "PMID 21054786 human GMP-bound PRTFDC1 structure and very "
        "low transfer activity. UniProt Q9NRG1 also lists IMP and "
        "PRPP. Assume mutually exclusive binding, permissive Mg and "
        "negligible chemistry over a short pulse. Assume symmetric "
        "1/(U T) association and 2 T residence, no affinity ranking."
    )


free = cell.stock(cytosol, "available_prtfdc1_sites", U)
ligands = {"gmp": gmp, "imp": imp, "prpp": prpp}
held = {name: cell.stock(cytosol, "prtfdc1_" + name, U) for name in ligands}
parts: tuple[Component, ...] = (
    *(PurineOccupancy(site=free, free=pool, bound=held[name]).named("prtfdc1_" + name)
      for name, pool in ligands.items()),
    Access(pool=free).named("prtfdc1_access"),
    synthesis(free, 0 * U / T, source="Optional PRTFDC1 cohort."),
    degradation(free, 0.05 / T, source="Assume bound protection, free lifetime 20 T like PRPS2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, *held.values())}
