"""R-HSA-427337 and PMID 14610093 support MBD2 at methylated
human rRNA promoters. R-HSA-5227490 motivates local DNMT1 activity.
Use accessible nuclear DNMT1 with rapid NoRC recruitment implicit.
Require both strands marked here, without excluding binding elsewhere
to other forms. Each complete promoter costs two SAM across this and
the preceding DNMT3B step. No extra copies enter global CpG stocks.

Compare MBD2 available to GPN1 and NuRD before and after maintenance.
Include occupied in MBD2 and promoter inventories. Retain the occluded
state after reader departure during this interval.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l04_norc_dnmt as local, l07_dnmt1 as maintenance
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nurd_bridge import mbd2
from runs.contributions.l09_phf20l1 import exposed
from runs.nuclear_inventory import cell, nucleus


class RdnaMaintenance(maintenance.Maintenance):
    source = "Assume exposed DNMT1 competent at rDNA. Borrow 0.3/(U² T) maintenance rate."


class Mbd2Promoter(NucleosomeContact):
    source = "Assume one reader per completed dyad at 1/(U T) capture and 2 T residence."


full = cell.stock(nucleus, "rdna_cpg_both", U)
bound = cell.stock(nucleus, "rdna_cpg_mbd2", U)
parts: tuple[Component, ...] = (
    RdnaMaintenance(bound=exposed, hemi=local.marked, full=full,
                    sam=local.writer.sam, sah=local.writer.sah),
    Mbd2Promoter(reader=mbd2, free=full, bound=bound),
)
start: dict[Stock, Quantity] = {full: 0 * U, bound: 0 * U}
