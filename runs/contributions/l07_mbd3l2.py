"""MBD3L2 holds MBD3-containing deacetylase modules off methyl-CpG sites.

R-HSA-9940474 and PMID 15701600 support MBD3 and NuRD associations.
Assume one MBD3L2 can bind either GATAD2 variant. No direct methyl-CpG
recognition. For a limiting comparison hold the module outside CHD3
recruitment until release. Retain HDAC activity. This is a partition
hypothesis, without direct inhibition of CHD3 or of MBD2 assembly.

Give equal MBD2 and MBD3 to a limiting 2:2:4 core pulse. Vary MBD3L2
from 0 to 0.5 U. Follow CHD3 assembly and MBD3L1 occupancy of maintained
dyads. Both new states count once against MBD3, MBD3L2 and total core,
each reserving its own adaptor. Use a closed conditional cofactor pulse.
Hepatocyte totals cannot establish active nuclear availability here.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import Deacetylation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nurd_bridge import bridged
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Mbd3l2Capture(NucleosomeContact):
    source = "PMID 15701600. Assume MBD3L1 contact scale of 1/(U T) with 2 T dwell."


factor = cell.stock(nucleus, "free_mbd3l2", U)
start: dict[Stock, Quantity] = {factor: 0 * U}
parts: tuple[Component, ...] = (RemodelerAccess(pool=factor).named("mbd3l2_access"),)
for key in ("mbd3_a", "mbd3_b"):
    held = cell.stock(nucleus, f"mbd3l2_{key}", U)
    start[held] = 0 * U
    parts += (
        Mbd3l2Capture(reader=factor, free=bridged[key], bound=held).named(f"mbd3l2_capture_{key}"),
        Deacetylation(catalyst=held, substrate=acetylated, recovered=unmarked).named(f"mbd3l2_erase_{key}"),
    )
