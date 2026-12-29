"""WLS left at the surface after WNT3A release is endocytosed to early endosomes.

Set the traced share of l03_porcn above zero and compare ER WLS for
the next WNT3A, secreted WNT3A over later rounds and WLS lost to the
lysosomal branch as pit access, early PI3P, retromer trimers or DOP1B
vary. Endocytosed WLS joins the pool that l11_wls_retromer and
l11_dop1b return to the Golgi and ER. Count WLS once across surface,
endocytosed, retromer-bound, carrier, Golgi, ER and lost forms. With
the traced share at zero the lumped return stands and nothing here
moves. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_porcn as er
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_dop1b import wls
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WlsEndocytosis(Component):
    source = (
        "R-HSA-3247847 Q5T9L3. PMID 22027831 a conserved YXXphi motif "
        "in WLS drives its clathrin and AP2 dependent internalization "
        "and is needed for recycling and Wnt signaling. PMID 18160347, "
        "PMID 18193032 and PMID 18160348 internalized Wls is retrieved "
        "by retromer and degraded without it. The release step uses "
        "the l03_porcn transit and its traced share, so WNT3A release "
        "is the same on both paths and each WLS is counted once. AP2 "
        "is not a separate stock here. Entry reads the shared DAB2 "
        "pit proxy of l11_dab2 as clathrin pit access, not consumed, "
        "at the 0.5/(U T) used for receptors in l05_cadm4, borrowed. "
        "Only WNT3A arrivals are traced. The WNT1, WNT2 and WNT16 "
        "routes that reuse the processing class share the parameter "
        "but keep the lumped return until given a traced branch. "
        "PMID 35579278 EV2 Table 3 row 6264 estimates 8140 WLS copies "
        "per hepatocyte, whole cell, not mapped to U."
    )
    complex_: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    uptake = parameter(0.5 / (U * T), nonnegative=True)
    release = cycle(rate=er.processing.transit * er.processing.traced * complex_,
                    per_cycle=[spend(1, complex_), form(1, outside), form(1, surface)],
                    publish_extent=True)
    internalize = cycle(rate=uptake * pits * surface, per_cycle=[move(1, surface, inside)],
                        publish_extent=True)


surface = cell.stock(cytosol, "surface_wls", U)
parts: tuple[Component, ...] = (
    WlsEndocytosis(complex_=er.arrived, outside=er.outside, surface=surface, pits=pit,
                   inside=wls).named("l11b_wls_endocytosis"),
)
start: dict[Stock, Quantity] = {surface: 0 * U}
