"""RUNX2 pairs with the SMAD1:SMAD4 trimer before promoter contact.

Reactome R-HSA-8877941 (release 99, nucleoplasm): RUNX2 binds SMAD1
in the nucleus. Wang et al. 2007 (J Biol Chem 282:10742, PMID
17215250), osteoblasts: Smad1 interacts with the OSE2-a site of the
Smad6 promoter through Runx2, and BMP-2 with Smad1 displaces Smurf1
from that site. The abstract gives no affinity or rate, and does
not say whether the pair forms on or off DNA.

Already present. l04_smad6_runx2 builds the same promoter state in
the other order: RUNX2 on OSE2-a first, then the trimer. This file
adds the nucleoplasmic pair of the Reactome event and lets it dock
as a unit into that existing RUNX2:SMAD1:SMAD4 promoter state, so
both orders end in one occupied form with one output.

What limits. Without BMP input the trimer is absent and no pair
forms. With it, the scarcer of nuclear RUNX2 (l09_runx2_skp2) and
the trimer (l07_smad) limits. The free pair withdraws RUNX2 from SP7
pairing, the HEY1 hold and the SKP2 dock, and the trimer from ID1
sites and CBP loading, even when no SMAD6 promoter is vacant. A
docked pair may leave whole or lose its trimer first, so the two
routes exchange through the promoter. Sum runx2_smad1_smad4 into
RUNX2 and trimer totals.

Assumed. A 1:1 pair of RUNX2 with one trimer, the 1/(U T) contact
and 2 T residence of other nuclear contacts, and open-chromatin
docking at the l04_nkx28 scale. Paired RUNX2 is out of reach of
SKP2 for its residence. SMURF1 on RUNX2 is not represented in the
nucleus: unknown, not zero. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_smad6_runx2 as site, l12_smad6 as gene
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad import heterotrimer
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class RunxSmadPairing(NucleosomeContact):
    source = (
        "R-HSA-8877941; PMID 17215250: Smad1 acts at OSE2-a through "
        "Runx2. Assume a 1:1 nucleoplasmic pair with the SMAD1:SMAD4 "
        "trimer, 1/(U T) contact and 2 T residence. Not measured."
    )


class PairDocking(PromoterBinding):
    source = (
        "PMID 17215250. The preformed pair docks on a vacant SMAD6 "
        "promoter into the RUNX2:SMAD1:SMAD4 state of l04_smad6_runx2. "
        "Borrow the open-dependent 1/(U T) encounter and 2 T residence."
    )


pair = cell.stock(nucleus, "runx2_smad1_smad4", U)
parts: tuple[Component, ...] = (
    RunxSmadPairing(reader=heterotrimer, free=runx2, bound=pair).named("l04_runx2_smad1_pairing"),
    PairDocking(free=pair, vacant=gene.vacant, bound=site.tethered, opened=ac.opened,
                closed=ac.closed).named("l04_runx2_smad1_docking"),
    # Separation and docking both draw the free pair, owned here.
    RemodelerAccess(pool=pair).named("l04_runx2_smad1_access"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
