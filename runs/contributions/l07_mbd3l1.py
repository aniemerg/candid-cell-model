"""MBD3L1 lowers free MBD2 bridge availability at maintained CpGs.

R-HSA-9941683, PMID 15456747. Use only an MBD3L1-positive context
(PMID 12504854). Keep MBD3 out of this assembly. Both GATAD2
alternatives receive one MBD3L1 each in separate complexes, retaining
the existing 2:2:4 deacetylase module. MBD2 mediates methylated DNA
recognition. Assume one representative dyad per occupied complex,
unavailable to TET2 until release. No direct DNA binding by MBD3L1.
Hepatocyte total copies and half-lives cannot set this nuclear fraction.

At fixed MBD2 and methylated sites compare 0 and 0.5 U MBD3L1.
Follow TET2 substrate, PWWP2A-accessible core and MBD3 bridge assembly.
Include both new states per paralog in every subunit balance. Include
each occupied state in maintained dyads. Retain basal HDAC activity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.acetylation import Deacetylation
from runs.contributions.l07_dnmt1 import full
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nurd_bridge import bridged
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class Mbd3lContact(NucleosomeContact):
    source = "PMID 15456747. Assume 1/(U T) contact and 2 T dwell for partner and DNA."


factor = cell.stock(nucleus, "free_mbd3l1", U)
start: dict[Stock, Quantity] = {factor: 0 * U}
parts: tuple[Component, ...] = (RemodelerAccess(pool=factor).named("mbd3l1_access"),)
for key in ("mbd2_a", "mbd2_b"):
    paired = cell.stock(nucleus, f"mbd3l1_{key}", U)
    resident = cell.stock(nucleus, f"mbd3l1_{key}_cpg", U)
    start.update({paired: 0 * U, resident: 0 * U})
    parts += (
        Mbd3lContact(reader=factor, free=bridged[key], bound=paired).named(f"mbd3l1_capture_{key}"),
        Mbd3lContact(reader=paired, free=full, bound=resident).named(f"mbd3l1_dna_{key}"),
        RemodelerAccess(pool=paired).named(f"mbd3l1_{key}_access"),
        *(Deacetylation(catalyst=pool, substrate=acetylated, recovered=unmarked)
          .named(f"mbd3l1_{key}_erase_{i}") for i, pool in enumerate((paired, resident))),
    )
