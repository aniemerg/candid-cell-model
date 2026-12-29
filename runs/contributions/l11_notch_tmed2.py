"""Golgi p24 dimers restrain surface delivery of mature NOTCH1 heterodimers.

With a Golgi p24 dimer pulse, or COPI return of p24 slowed, compare
furin-cleaved NOTCH1 held in the Golgi with surface receptor offered to
DLL1 and the S2 stubs that follow. The restraint reads the p24 pool and
holds no receptor, so counts of NOTCH1 and p24 are unchanged. Without
Golgi p24 dimers delivery is as before. Implemented, not exercised.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, parameter, reads_amount, reads_flow
from runs.contributions.l02_notch_fringe import deliveries
from runs.contributions.l11_p24 import cargo as p24


class NotchExportRestraint(Component):
    source = (
        "R-HSA-1912382 for the unextended and R-HSA-1912379 for the "
        "Fringe-modified P46531 heterodimer, Q15363 TMED2 as negative "
        "regulator of both. PMID 10366590 loss of the C. elegans p24 protein "
        "SEL-9 raises surface accumulation and activity of LIN-12 and "
        "GLP-1, studied mainly with mutant receptors. PMID 9244302 and "
        "PMID 11135303 event references. Borrow the sign only for "
        "human NOTCH1. Read the generic Golgi p24 dimer of l11_p24 as "
        "the TMED2-containing form. Assume hyperbolic restraint with a "
        "1 U midpoint, equal for every EGF12 glycoform. This factor "
        "absorbs a transient p24 to cargo retention complex that is "
        "not counted, so p24 is not made limiting by NOTCH1 here. "
        "PMID 35579278 EV2 Table 3 row 5787 estimates 1.37e6 TMED2 "
        "copies per hepatocyte, whole cell, not mapped to U."
    )
    restraint: Stock = reads_amount(U)
    export: Flow = reads_flow(U / T)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    hold = control(target=export, replace=export.baseline * midpoint / (midpoint + restraint))


parts: tuple[Component, ...] = tuple(
    NotchExportRestraint(restraint=p24, export=delivery.expose).named(
        "l11b_tmed2_notch1_" + name + "_export")
    for name, delivery in deliveries.items()
)
start: dict[Stock, Quantity] = {}
