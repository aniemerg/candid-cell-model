"""Internalized WLS:WNT3A is sorted into multivesicular bodies for exosome release.

Vary pit access and compare soluble secreted WNT3A, ER WLS left for
the next client and Rab27B and VAMP5 dependent exosome cargo. The
diverted complex leaves the cell whole, so WLS on this route is not
returned to the ER. Count WLS and WNT3A once each in the endosomal
stock and in every MVB or released cargo unit that came from it.
DAB2 of l11_dab2 associates with pits in a default run, near 0.6 U at
balance, so a small share of arrivals takes this route whenever a
WNT3A pulse is followed. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_porcn import arrived
from runs.contributions.l11_dab2 import pit
from runs.contributions.l11_rab27b import internal
from runs.contributions.l11_ykt6 import double as ykt6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WlsExosomeSorting(Component):
    source = (
        "R-HSA-3781943 Q5T9L3 with P56704. PMID 23260141 active Wnt "
        "and Evi/WLS leave human cells on exosomes, PMID 19837038 "
        "vesicular Evi release at synapses, PMID 22983114 and "
        "PMID 19442504 event references. l03_porcn lumps post-Golgi "
        "transit, ligand release and WLS return. Take the diverted "
        "fraction from the same WLS:WNT3A pool, with entry proportional "
        "to the shared pit-associated adaptor as in l05_cadm4, read and "
        "not consumed. Assume 0.05/(U T) entry, a tenth of the lumped "
        "release at unit pit access, so the exosome share stays minor, "
        "and 0.5/T inclusion into intraluminal vesicles with ESCRT "
        "permissive. PMID 22983114 states that transport of Wnts with "
        "the cargo receptor Evi/WLS through endosomal compartments onto "
        "exosomes requires the R-SNARE Ykt6, so inclusion is gated on "
        "the doubly prenylated YKT6 of l11_ykt6, read and retained, at "
        "an assumed 0.5 U half-response; no Ykt6 dependence was "
        "quantified. That pool is also spent on Golgi STX5:GOSR1:BET1L "
        "assembly, so exosomal Wnt release and Golgi SNARE supply "
        "compete for the same lipidated R-SNARE. The measured exosome "
        "fraction is not transferred. One release equivalent per "
        "complex joins the generic MVB cargo of l11_rab27b, whose "
        "Rab27B delivery and VAMP5 fusion are unchanged. The other WNT "
        "ligands of the event take the same two steps through "
        "l11b_wnt_exosome_ykt6, which reuses this component. "
        "PMID 35579278 EV2 Table 3 row 6264 estimates "
        "8140 WLS copies per hepatocyte, whole cell, not mapped to U."
    )
    complex_: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    snare: Stock = reads_amount(U)
    uptake = parameter(0.05 / (U * T), nonnegative=True)
    inclusion = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.5 * U, nonnegative=True)
    internalize = cycle(rate=uptake * pits * complex_,
                        per_cycle=[move(1, complex_, endosomal)], publish_extent=True)
    package = cycle(rate=inclusion * endosomal * snare / (half + snare),
                    per_cycle=[move(1, endosomal, cargo)], publish_extent=True)


endosomal = cell.stock(cytosol, "endosomal_wls_wnt3a", U)
parts: tuple[Component, ...] = (
    WlsExosomeSorting(complex_=arrived, pits=pit, endosomal=endosomal, snare=ykt6,
                      cargo=internal).named("l11b_wls_wnt3a_exosome_sorting"),
)
start: dict[Stock, Quantity] = {endosomal: 0 * U}
