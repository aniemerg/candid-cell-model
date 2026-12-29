"""SIN3A sets visit MeCP2-bound methylated CpGs and deacetylate there.

Reactome R-HSA-9005995 (release 99, nucleoplasm): MECP2 binds the
SIN3A corepressor complex (SIN3A, HDAC1 or HDAC2 and partners). Nan
et al. 1998 (Nature 393:386, PMID 9620804): the region of MeCP2
holding its repression domain associates with mSin3A and histone
deacetylases, and trichostatin A relieves repression in vivo. Klose
and Bird 2004 (J Biol Chem 279:46490, PMID 15322089), rodent tissue,
cultured cell and Xenopus oocyte extracts: only a small amount of
MeCP2 is with Sin3a and the contact is not stable. Neither gives a
rate or a fraction.

Already present. l07_mecp2_sin3a docks the SIN3A set on the
MeCP2-bound BDNF promoter and tracks no acetyl mark there. This file
adds the other MeCP2 site class of l07_mecp2, maintained CpGs, and
the deacetylase output that the inhibitor result points to.

Model. One available SIN3A set (l07_sin3a) docks on one MeCP2-bound
background CpG. While docked it removes H3K27 acetyl marks from the
shared nuclear pool at the retained-set activity of l07_sin3a, and
MeCP2 stays on its site. Leaving returns both.

What limits. With maintained CpGs supplied at 1 U, bound MeCP2 is
plentiful and the 1 U SIN3A set is the scarce partner, shared with
FAM60A slots, MNT, ING2, SAP30L, CCND1 and the BDNF dock. The short
residence keeps the docked share small, as measured. Each visit
lowers shared H3K27ac, which BRD4 and YEATS4 recruitment read, and
competes with SMRT-HDAC3 capture at the same sites (l04_mecp2_ncor).
Count each docked unit once in SIN3A, MeCP2 and CpG totals.

Assumed. Residence of 0.5 T, a quarter of the usual 2 T, encodes
the unstable contact and is not a measurement. Local marks near
methylated CpGs are not separated from the shared pool. Measured
context, not mapped to U or T: hepatocyte HDAC2 1.81e4 copies per
cell (Niu et al. 2022, PMID 35579278, EV2 Tab3 row 7821), half-lives
SIN3A 30.6 and 31.5 h and MeCP2 120 and 136 h (Mathieson et al.
2018, PMID 29449567, Data 2 rows 4366 and 2605). No tested behavior
is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_mecp2 as m, l07_sin3a as sin
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class TransientDock(Component):
    source = (
        "R-HSA-9005995, PMID 9620804, PMID 15322089. One SIN3A set per "
        "MeCP2-bound CpG. Borrow the 1 T capture at unit inputs used for "
        "other SIN3A docks. Assume 0.5 T residence for an unstable contact."
    )
    reader: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    dock = cycle(
        rate=association * reader * free,
        per_cycle=[spend(1, reader), spend(1, free), form(1, bound)], publish_extent=True,
    )
    leave = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, reader), form(1, free)],
    )


class DockedErasure(sin.Sin3aErasure):
    source = (
        "PMID 9620804: repression needs deacetylase activity. Use the "
        "l07_sin3a retained-set H3K27ac activity for the docked set. "
        "The enzyme is retained. Water and acetate are implicit."
    )


docked = cell.stock(nucleus, "other_cpg_mecp2_sin3a", U)
# The SIN3A set has its one policy in its l07_sin3a docking and the
# MeCP2-bound CpGs have theirs in l07_mecp2. Only release draws the dock.
parts: tuple[Component, ...] = (
    TransientDock(reader=sin.complex_free, free=m.occupied, bound=docked).named("l04_mecp2_sin3a_cpg_dock"),
    DockedErasure(active=docked, marked=acetylated, vacant=unmarked).named("l04_mecp2_sin3a_cpg_erasure"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
