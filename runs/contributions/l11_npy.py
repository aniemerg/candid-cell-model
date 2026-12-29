"""Compare dense-core release and Gi2 exchange at fixed calcium
with different Y2 surface supply. Use coexpressed receptors only
for an autocrine pulse. Include docked, primed, opened, free NPY
and Y2/Y4-bound NPY in the peptide balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l11_cadps2 as dcv, l12_npy2r as y2
from runs.contributions.l05_npy4r import npy
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NpyPriming(dcv.DenseCoreRelease):
    source = (
        "P01303 PMID 28634208 calcium-dependent NPY reporter release "
        "in mammalian sensory neurons. Select full fusion with one "
        "preprocessed payload per granule, borrowing CADPS2 priming "
        "and SNARE pairing and the shared orexin route allocations."
    )


class NpyDischarge(Component):
    source = "Assume 0.5 T pore discharge as for orexin, one mature NPY equivalent per unit."
    opened: Stock = reads_amount(U)
    fused: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    rate = parameter(2 / T, nonnegative=True)
    discharge = cycle(rate=rate * opened, per_cycle=[move(1, opened, fused), form(1, peptide)],
                      publish_extent=True)


class NpyRecognition(y2.Y2Coupling):
    source = (
        "P01303 PMID 35165283 NPY-receptor recognition. Assume "
        "intact NPY and PYY have comparable Y2 rates at 1 U ligand. "
        "Retain Gi2 as representative. Ignore NPY truncation."
    )


docked, primed, opened, bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "docked_npy_granules", "cadps2_primed_npy", "open_npy_granules", "npy_1_36_bound_npy2r"))
parts: tuple[Component, ...] = (
    Access(pool=primed).named("npy_primed_access"),
    Access(pool=npy).named("npy_receptor_choice"),
    NpyPriming(docked=docked, caps=dcv.caps, occupied=primed, fused=opened, signal=dcv.calcium,
               ready=dcv.ready, cis=dcv.cis),
    NpyDischarge(opened=opened, fused=dcv.fused, peptide=npy),
    NpyRecognition(ligand=npy, receptor=y2.free, complex_=bound, inactive=y2.resting,
                   switched=y2.active, donor=y2.gtp, displaced=y2.gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
