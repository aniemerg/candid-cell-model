"""Retain the existing IKZF1:GATA1 footprint during NuRD occupancy.

R-HSA-9944893. PMC2648246 reports Ikaros-dependent HDAC1 and Mi-2
recruitment at human gamma promoters in transgenic mouse fetal liver.
Choose CHD4 with a preassembled HDAC1-compatible core in the existing
MBD3:GATAD2A pool. This comparison excludes the separate HDAC2 core
assembly input. Exact accessory composition remains provisional.
Hepatocyte GATAD2A and HDAC2 measurements cannot set erythroid exposure.

At fixed selector and IKZF1 pulses compare absent and 0.5 U assembled
NuRD. Follow HBG1 selector occupancy and translation. The contact must
release before the underlying repressed footprint can clear. Include it
once in HBG1, GATA1, IKZF1 and assembled NuRD totals. Retain ordinary
K27 activity as in l07_chd4_nurd without adding a local catalytic effect
or inferring ATP-driven promoter eviction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import Deacetylation
from runs.contributions.l07_chd4_nurd import assembled
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_ikaros import repressed
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class GammaNurdContact(NucleosomeContact):
    source = "PMC2648246. Borrow nuclear NuRD 1/(U T) capture and 2 T residence."


retained = cell.stock(nucleus, "hbg1_ikzf1_gata1_chd4_nurd", U)
start: dict[Stock, Quantity] = {retained: 0 * U}
parts: tuple[Component, ...] = (
    GammaNurdContact(reader=assembled, free=repressed, bound=retained),
    RemodelerAccess(pool=repressed).named("hbg1_ikaros_access"),
    Deacetylation(catalyst=retained, substrate=acetylated, recovered=unmarked).named("hbg1_nurd_erase"),
)
