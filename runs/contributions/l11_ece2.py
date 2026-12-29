"""Conditional acidic secretory-compartment maturation of endothelin.

Supply big ET-1. Both precursor and processed vesicles compete for
shared exocyst and SNARE sets, so slow maturation permits precursor
escape. Sum both mobile, tethered and released forms for the peptide
balance. Count one complementary fragment per mature ET-1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions import l11_exocyst as ex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndothelinProcessing(Component):
    source = (
        "P0DPD6 PMID 12560336 big ET-1 Km 0.4 micromolar, distinct "
        "from peptide E. Assume 1 micromolar/U accessible precursor. "
        "PMID 7797512 bovine ECE2 and CHO secretion, acidic optimum. "
        "Assume permissive vesicular pH, water buffered, one peptide "
        "equivalent per carrier and cleavage only before tethering. "
        "Match 1/T maximal turnover to exocyst capture at unit sites, "
        "allow both requests at two precursor pools/T. Use generic "
        "exocyst delivery as an assumed constitutive secretory route."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.4 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    process = cycle(rate=turnover * enzyme * precursor / (half + precursor),
                    per_cycle=[move(1, precursor, mature), form(1, fragment)], publish_extent=True)


enzyme, big, mature, fragment, big_bound, bound, big_out, outside = (
    cell.stock(cytosol, name, U) for name in
    ("secretory_active_ece2", "vesicular_big_et1", "vesicular_et1", "big_et1_c_terminal_fragment",
     "tethered_big_et1", "tethered_et1", "outside_big_et1", "outside_et1")
)
route = EndothelinProcessing(enzyme=enzyme, precursor=big, mature=mature, fragment=fragment)
parts: tuple[Component, ...] = (
    route,
    ex.Exocyst(mobile=big, free=ex.free, bound=big_bound, membrane=big_out,
               ready=ex.ready, cis=ex.cis).named("big_et1_release"),
    ex.Exocyst(mobile=mature, free=ex.free, bound=bound, membrane=outside,
               ready=ex.ready, cis=ex.cis).named("et1_release"),
    synthesis(enzyme, 0 * U / T, source="Optional zinc-loaded ECE2 pulse."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (enzyme, big, mature, fragment, big_bound, bound, big_out, outside)
}
