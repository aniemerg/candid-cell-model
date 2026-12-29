"""R-HSA-9006050. MeCP2 holds a SIN3A set on the BDNF promoter.

Martinowich 2003 (PMID 14593184, neurons) describes a MeCP2, histone
deacetylase and mSin3A repression complex on the Bdnf regulatory
region that dissociates when transcription rises. Nan 1998 (PMID
9620804) maps the mSin3A and deacetylase contact to the region of
MeCP2 holding its repression domain, and trichostatin A relieves
repression. Chen 2003 (PMID 14593183) places MeCP2 on promoter III.
None of them gives a rate or occupancy.

MeCP2 binding of the methylated promoter is already in l07_mecp2.
Deepen only the next step. One SIN3A set of l07_sin3a, taken to
carry its deacetylase, docks on a MeCP2-bound promoter. MeCP2 cannot
leave while the set is docked. So the same reader and promoter give
fewer free promoters and less BDNF message when SIN3A is available,
and the docked set is lost to FAM60A promoter slots, MNT, ING2,
SAP30L and the CCND1 footprint. Less message reaches BDNF
translation and TrkB-dependent S6 marking in l05_bdnf_s6.

The MeCP2-only state stays silent as before, so docking deepens
repression only by holding MeCP2 longer. No acetyl mark is tracked
on this promoter. The fixed silent state absorbs local deacetylation
by the docked set. Depolarization, calcium-dependent MeCP2
phosphorylation and loss of CpG methylation are not assigned.

Conditional on the neuronal comparison of l07_mecp2: the promoter
cohort starts at zero. Compare equal promoter and MeCP2 with and
without the SIN3A set. Count each docked promoter once in promoter,
MeCP2 and SIN3A sets. The hepatocyte half-lives (PMID 29449567,
Data 2: MECP2 120 and 136 h, row 2605; SIN3A 30.6 and 31.5 h, row
4366) are not mapped to T. MeCP2 keeps no loss over this pulse and
SIN3A keeps its one loss in l07_sin3a. Implemented and parsed only,
not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_mecp2 as reader, l07_sin3a as sin
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class CorepressorDock(NucleosomeContact):
    source = (
        "PMID 14593184, 9620804. One SIN3A set per MeCP2-bound promoter. "
        "Borrow the l07_sin3a 1 T capture at unit inputs and 2 T residence."
    )


docked = cell.stock(nucleus, "bdnf_mecp2_sin3a", U)
# The SIN3A set has its one policy through its l07_sin3a docking. The
# MeCP2-bound promoter is now drawn by MeCP2 release and by this dock,
# so its one policy is added in its owner's file, l07_mecp2. The docked
# state is drawn only by its own release.
parts: tuple[Component, ...] = (
    CorepressorDock(reader=sin.complex_free, free=reader.repressed,
                    bound=docked).named("l07b_bdnf_mecp2_sin3a_dock"),
)
start: dict[Stock, Quantity] = {docked: 0 * U}
