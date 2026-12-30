"""Conditional hepatic TCF19 recruitment feeds the existing FBP1 supply.

R-HSA-9944706, PMID 29042441. Transfer HepG2 promoter occupancy,
CHD4 association and repression direction to a responsive hepatic
cohort. Select the existing GATAD2A/MBD3 assembly. Treat the two
HDAC sites per core as HDAC2 in this scenario. Hepatocyte totals
(PMID 35579278 EV2 Tab3) of 18100 HDAC2 and 23700 GATAD2A copies
allow at most 9050 such units at these totals, before competing uses.
Free fractions, ploidy and U per copy unresolved. Total GATAD2A
half-life near 17.5 h (PMID 29449567) cannot set a complex lifetime.

At 0.001 U sites supply 0.1 U/T FBP1 through the existing synthesis
rate and compare 0 vs 0.5 U TCF19 at equal K4me3 and assembled NuRD.
Follow active FBP1 and F1,6BP use by aldolase. No expression in the
default nonhepatic case. Both contacts reserve one site, one reader
and one K4me3. Only the final state holds a NuRD unit. Preserve its
K27 activity without assuming local erasure of a specific lysine.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import l10_fbp1 as liver
from runs.contributions.l07_chd4_nurd import assembled
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class HepaticReader(Component):
    source = (
        "PMID 29042441. Approximate local K4me3 by bulk fraction "
        "at 4 U H3. Assume 1/(U T) capture at full marking and 2 T dwell."
    )
    reader: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    mark: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * reader * free * mark / (4 * U),
                 per_cycle=[spend(1, reader), spend(1, free), spend(1, mark), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, reader), form(1, free), form(1, mark)])


class HepaticContact(NucleosomeContact):
    source = "PMID 29042441. Borrow NuRD reader 1/(U T) encounter and 2 T residence."


class FbpSupply(Component):
    source = (
        "Assume rapid RNA equilibration and translation. Occupied NuRD "
        "excludes productive output. Reserve 0.0001 U insensitive weight "
        "for residual supply and the zero-site limit."
    )
    supply: Flow = reads_flow(U / T)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    _open = free + occupied + 0.0001 * U
    repress = control(target=supply, replace=supply.baseline * _open / (_open + blocked))


factor, vacant, held, bound = (
    cell.stock(nucleus, key, U) for key in (
        "free_tcf19", "fbp1_vacant", "fbp1_tcf19_k4me3", "fbp1_tcf19_k4me3_nurd",
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, vacant, held, bound)}
supply, = (p for p in liver.parts if isinstance(p, pt.Synthesis) and p.protein.key == liver.fbp1_assembly.chain.key)
parts: tuple[Component, ...] = (
    HepaticReader(reader=factor, free=vacant, mark=me3, occupied=held),
    HepaticContact(reader=assembled, free=held, bound=bound),
    FbpSupply(supply=supply.produce, free=vacant, occupied=held, blocked=bound),
    Deacetylation(catalyst=bound, substrate=acetylated, recovered=unmarked).named("fbp1_nurd_erase"),
    RemodelerAccess(pool=factor).named("tcf19_access"),
    RemodelerAccess(pool=held).named("fbp1_tcf19_access"),
    pt.synthesis(factor, 0 * U / T, source="Optional hepatic TCF19 input."),
    pt.degradation(factor, 0.1 / T, source="Borrow free nuclear factor lifetime of 10 T."),
)
