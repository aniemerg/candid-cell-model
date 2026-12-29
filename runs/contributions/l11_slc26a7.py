"""Calcium-independent thyroid halide flux alongside pendrin and ANO1.

Vary follicular chloride at fixed NIS supply and follow pendrin reversal.
Sum each halide independently across the two follicular pools and its
other transport partners. The channel has no obligatory counterion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_clic5 import IonPassage
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l08_pendrin import lumen_cl, lumen_i
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FollicularPassage(IonPassage):
    source = (
        "Q8TE54 RHEA:29823 PMID 31372509 thyroid iodide transport. "
        "Choose apical placement in this cohort. PMID 15591059 oocyte "
        "and HEK293 reversal potentials support similar Cl and I "
        "permeability. Hold pH fixed, neglect iodide block at low load. "
        "Borrow CLIC5 0.05/(U T) and equal volumes at zero voltage."
    )


active = cell.stock(cytosol, "thyroid_surface_slc26a7", U)
parts: tuple[Component, ...] = (
    FollicularPassage(channel=active, inside=chloride_in, outside=lumen_cl).named("slc26a7_chloride"),
    FollicularPassage(channel=active, inside=iodide, outside=lumen_i).named("slc26a7_iodide"),
    synthesis(active, 0 * U / T, source="Optional thyroid membrane cohort."),
    degradation(active, 0.1 / T, source="Borrow pendrin 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
