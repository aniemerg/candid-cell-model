"""Dilute external heme pulse in a compatible macrophage.

Compare cytosolic heme delivery and HRI activity with no alpha1
microglobulin. Count external, buffered, loaded, luminal and delivered
heme through export. Include engaged in hemopexin, heme and LRP1 totals.
Compare A2M uptake as hemopexin delivery occupies shared LRP1. Pending
receptor is inaccessible to both ligands until return.
Cytosol indexes plasma-facing pools as for the MSR1 particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_gower import heme
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HemePartition(Component):
    source = (
        "R-HSA-2168888. PMID 25538624 recombinant A1M supports multiple "
        "binding modes. Limit to first occupancy at low loading. PMID "
        "15947085 human LRP1 identification and COS uptake support "
        "hemopexin scavenging. Assume stable carriers, negligible "
        "hemopexin release and lysosomal protein "
        "breakdown. Extend macrophage HRG1 transport (PMID 23395172) "
        "to this luminal heme pool, assuming buffered driving force and "
        "available heme b after transfer. Match unit binding hazards "
        "at 1/T to isolate abundance, cap at twice that, and use MSR1 "
        "2 T uptake scale for release and unit HRG1 transit. "
        "R-HSA-2230983 split prior 2 T uptake at unit LRP1 into "
        "1 T encounter and 1 T internalization as in A2M, followed "
        "by 1 T recovery. Protect occupied and returning receptor."
    )
    external_heme: Stock = reads_amount(U)
    a1m: Stock = reads_amount(U)
    buffered: Stock = reads_amount(U)
    hpx: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    pending: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    hrg1: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    uptake = parameter(1 / T, nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    clearance = parameter(0.5 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(external_heme, capacity=ceiling * external_heme, grant=proportional)
    bind = cycle(rate=binding * external_heme * a1m,
                 per_cycle=[move(1, external_heme, buffered), spend(1, a1m)])
    dissociate = cycle(rate=release * buffered,
                       per_cycle=[move(1, buffered, external_heme), form(1, a1m)])
    load = cycle(rate=capture * external_heme * hpx,
                 per_cycle=[move(1, external_heme, loaded), spend(1, hpx)])
    dock = cycle(rate=docking * loaded * receptor,
                 per_cycle=[move(1, loaded, engaged), spend(1, receptor)])
    internalize = cycle(rate=uptake * engaged,
                        per_cycle=[move(1, engaged, lumen), form(1, retired), form(1, pending)],
                        publish_extent=True)
    recycle = flow(source=pending, target=receptor, rate=recovery * pending)
    export = flow(source=lumen, target=cyt, rate=clearance * hrg1 * lumen, publish_total=True)


outside, a1m, buffered, hpx, loaded, receptor = (
    cell.stock(cytosol, name, U) for name in
    ("external_heme_b", "external_alpha1_microglobulin", "a1m_heme", "external_hemopexin",
     "hemopexin_heme", "surface_lrp1")
)
engaged = cell.stock(cytosol, "surface_lrp1_hemopexin_heme", U)
pending = cell.stock(cytosol, "lrp1_returning_from_hemopexin_uptake", U)
retired = cell.stock(lysosome, "retired_hemopexin_equivalents", U)
lumen = cell.stock(lysosome, "heme_b", U)
hrg1 = cell.stock(lysosome, "active_hrg1", U)
route = HemePartition(external_heme=outside, a1m=a1m, buffered=buffered, hpx=hpx,
                      engaged=engaged, pending=pending,
                      loaded=loaded, receptor=receptor, retired=retired, lumen=lumen, hrg1=hrg1, cyt=heme)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.1 * U / T, source="Effective delivery to maintain 1 U.") for s in (hrg1, receptor)),
    *(degradation(s, 0.1 / T, source="Assume MSR1 salvage 10 T lifetime.") for s in (hrg1, receptor)),
)
start: dict[Stock, Quantity] = {
    engaged: 0 * U, pending: 0 * U,
    outside: 0 * U, a1m: 0 * U, buffered: 0 * U, hpx: 1 * U, loaded: 0 * U,
    receptor: 1 * U, retired: 0 * U, lumen: 0 * U, hrg1: 1 * U,
}
