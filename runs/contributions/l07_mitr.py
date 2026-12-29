"""MEF2-associated HDAC9 short form recruits HDAC1 at SLC2A4.

Q9UKV0 MITR lacks the catalytic domain. PMID 10487760 supports MEF2A
interaction and recruitment of HDAC1 in vertebrate assays. Diabetes
2012 61:1404 reports HDAC9 repression of GEF/MEF2A-driven GLUT4
transcription. The short isoform assignment here is a hypothesis.
Do not apply full-length HDAC9 catalysis to this scaffold.

Compare matched GEF and HDAC1 pulses with and without nuclear MITR.
Each silent site holds the original promoter complex plus one MITR
and one HDAC1. Binding competes with HDAC4 for promoter occupancy
and with DNMT3A for HDAC1. Assume simultaneous partner recruitment,
no loss while recruited and K27ac as a shared substrate proxy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_cbx4_sumo import hdac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sin3b import Sin3bErasure
from runs.contributions.l07_slc2a4rg import occupied
from runs.nuclear_inventory import cell, nucleus, acetylated, unmarked
from runs.protein_turnover import synthesis, degradation


class MITRCapture(Component):
    source = "PMID 10487760. Match HDAC4 1/(U² T) association and 2 T residence."
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * enzyme * scaffold * promoter,
                    per_cycle=[spend(1, enzyme), spend(1, scaffold), spend(1, promoter), form(1, silent)])
    detach = cycle(rate=release * silent,
                   per_cycle=[spend(1, silent), form(1, promoter), form(1, enzyme), form(1, scaffold)])


class RecruitedErasure(Sin3bErasure):
    source = "Borrow SIN3B-associated HDAC1 rate on K27ac with buffered water."


mitr = cell.stock(nucleus, "hdac9_mitr", U)
silent = cell.stock(nucleus, "slc2a4_mitr_hdac1", U)
acetate = cell.stock(nucleus, "mitr_hdac1_acetate", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mitr, silent, acetate)}
parts: tuple[Component, ...] = (
    synthesis(mitr, 0 * U / T, source="Optional short isoform supply."),
    degradation(mitr, 0.1 / T, source="Borrow HDAC4 free lifetime of 10 T."),
    RemodelerAccess(pool=mitr).named("mitr_access"),
    MITRCapture(enzyme=hdac, scaffold=mitr, promoter=occupied, silent=silent),
    RecruitedErasure(catalyst=silent, substrate=acetylated, available=unmarked, product=acetate),
)
