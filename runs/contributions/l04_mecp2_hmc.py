"""MeCP2 binds dyads carrying 5-hydroxymethylcytosine.

Reactome R-HSA-9022453 (release 99, nucleoplasm): MECP2 binds
5hmC-DNA. Mellen et al. 2012 (Cell 151:1417, PMID 23260135), mouse
CNS cell types in vivo and binding assays: MeCP2 is the major 5hmC
binding protein in brain, binds 5hmC and 5mC DNA with similar high
affinities, and 5hmC is enriched in active genes. The R133C change
preferentially weakens 5hmC binding. Abstract only. No affinity
value is taken.

Already present. TET2 oxidizes one methyl group of maintained CpG
dyads to hmC, fC and caC (l02_tet2). That file took the limiting
case that oxidized dyads no longer bind MeCP2, citing weaker reader
engagement at hmCG (PMC5604027). Free MeCP2, 1 U, is shared by the
methylated BDNF promoter, other maintained CpG and its SIN3A and
SMRT-HDAC3 partners (l07_mecp2).

Model. One MeCP2 binds one hmC:mC dyad and leaves it unchanged.
Capture uses the mC value. Residence is 1 T, half the mC residence.
That is an assumed middle case between the similar affinities of
PMID 23260135 and the weak hmCG contact of PMC5604027, and is
replaceable in either direction by the release parameter.

What limits. Free MeCP2 is the limiting partner once TET2 has made
enough hmC dyads. MeCP2 held on them is withheld from the BDNF
promoter and other methylated sites, so BDNF template is freed and
fewer corepressor contacts form. A bound hmC dyad is outside the
second TET2 oxidation for its stay, so fC and caC appear later.
Count bound dyads in the hmC and MeCP2 totals.

Assumed. Formyl and carboxyl dyads keep no MeCP2 contact. Bound hmC
dyads recruit no corepressor and give no transcriptional gain here.
The hepatocyte half-life in the packet (120 and 136 h, PMID
29449567) is not used: no hours-to-T mapping exists, and MeCP2
keeps its existing treatment. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tet2 import hydroxy
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l07_mecp2 import mecp2
from runs.nuclear_inventory import cell, nucleus


class HydroxymethylCapture(TeadOccupancy):
    source = (
        "R-HSA-9022453, PMID 23260135. One MeCP2 per hmC:mC dyad. Borrow "
        "the l07_mecp2 1/(U T) capture. Assume 1 T residence, half that "
        "on fully methylated sites, between the two reports."
    )


bound = cell.stock(nucleus, "cpg_hmc_mc_mecp2", U)
# Free MeCP2 has its policy in l07_mecp2 and the hmC dyad in l02_tet2.
# Only release draws the bound dyad.
parts: tuple[Component, ...] = (
    HydroxymethylCapture(factor=mecp2, site=hydroxy, occupied=bound,
                         release=1 / T).named("l04_mecp2_hmc_capture"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
