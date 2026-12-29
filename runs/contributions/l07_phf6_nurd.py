"""Partition PHF6 between nucleolar UBTF1 and nucleoplasmic NuRD.

R-HSA-9941744 and PMC4358295 report RBBP4 recognition of PHF6.
Assume one exposed RBBP4 contact per assembled CHD4/MBD3/GATAD2A
unit, despite multiple RBBP copies. Free PHF6 can exchange between
nuclear regions. The bound peptide overlaps its nucleolar localization
signal, motivating retention during contact. No additional RBBP4 or
NuRD copy input inferred from total hepatocyte abundance.

At equal nucleolar PHF6 compare absent and supplied assembled NuRD
with exchange enabled. Follow PHF6:UBTF1, 47S output and CHD4 docking.
Both free regions and both contacts share a closed PHF6 pulse. Count
the NuRD contact once in the assembled inventory. Keep core K27
activity while occupied, without inferring locus-specific silencing.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.acetylation import Deacetylation
from runs.contributions.l01_phf6 import phf6
from runs.contributions.l07_chd4_nurd import assembled
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Phf6Exchange(Component):
    source = "PMC4358295. Optional symmetric exchange at 1/T, zero for isolated nucleolar pulse."
    nucleolar: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    mixing = parameter(0 / T, nonnegative=True)
    leave = flow(source=nucleolar, target=available, rate=mixing * nucleolar)
    enter = flow(source=available, target=nucleolar, rate=mixing * available)


class Phf6Contact(NucleosomeContact):
    source = (
        "PMC4358295 peptide Kd 7.1 ± 0.4 µM. Assume 10 µM/U and "
        "1/(U T) association for 0.71/T release. Transfer to intact "
        "complex is provisional."
    )


free = cell.stock(nucleus, "nucleoplasmic_phf6", U)
bound = cell.stock(nucleus, "phf6_chd4_nurd", U)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
exchange = Phf6Exchange(nucleolar=phf6, available=free)
parts: tuple[Component, ...] = (
    exchange, Phf6Contact(reader=free, free=assembled, bound=bound, release=0.71 / T),
    RemodelerAccess(pool=phf6).named("nucleolar_phf6_access"),
    RemodelerAccess(pool=free).named("nucleoplasmic_phf6_access"),
    Deacetylation(catalyst=bound, substrate=acetylated, recovered=unmarked).named("phf6_nurd_erase"),
)
