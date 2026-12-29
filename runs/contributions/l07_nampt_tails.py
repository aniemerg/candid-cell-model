"""Histone acetylation by the NAMPT-bound K538ac clock dimer.

R-HSA-9961803 infers H3K9, H3K14 and H4K16 from mouse work at
different loci (Doi et al., Cell S0092867406004442 and PMID 19299583).
Assume the competent fraction also bears CLOCK S446 phosphate. CRY
occupancy excludes writing. Resolve individual site expenditures,
without asserting co-occurrence on the same nucleosome. H3 positions
exchange with their shared pools. For K16 reassign 0.001 U from
l07_h4.h4k16_free to local instead of adding a second H4 cohort.

At equal NAMPT sites and matched CTD-independent clock input compare
0 and 1 U SIRT1. K9ac supplies BRD4 recognition and K14ac affects MORF.
Local H4 turnover competes for NAD and returns nicotinamide for NAMPT.
Sum local and local_ac with bulk K16 states to retain four U. Each
written position costs one donor independently of BMAL1 acetylation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_saga as saga, l07_sirt1 as s
from runs.contributions.l07_clocktails import ClockTails
from runs.contributions.l07_k18 import donor, coa
from runs.contributions.l07_nampt_clock import modified
from runs.contributions.l07_tftc import k14_free, k14_ac
from runs.nuclear_inventory import cell, nucleus


class NamptTailWriting(ClockTails):
    source = (
        "R-HSA-9961803. Borrow SIRT1 promoter 0.3/T K14 and 0.15/T "
        "K9 and K16 rates per dimer at 1 U donor and reference cohorts."
    )


local = cell.stock(nucleus, "nampt_h4k16", U)
local_ac = cell.stock(nucleus, "nampt_h4k16ac", U)
start: dict[Stock, Quantity] = {local: 0 * U, local_ac: 0 * U}
parts: tuple[Component, ...] = (
    NamptTailWriting(enzyme=modified, primary=k14_free, secondary=saga.k9_free, tail=local,
                     primary_ac=k14_ac, secondary_ac=saga.k9_ac, tail_ac=local_ac,
                     substrate=donor, product=coa),
    s.H4K16Turnover(enzyme=s.sirt1, modified=local_ac, available=local, cofactor=s.nad,
                    released=s.nicotinamide, acetyl_product=s.acetyl_adpr).named("nampt_k16_reset"),
)
