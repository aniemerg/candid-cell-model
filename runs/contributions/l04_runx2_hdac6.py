"""RUNX2 with HDAC6 takes the CDKN1A slot and silences it.

Reactome R-HSA-9008389 (release 99, nucleoplasm): RUNX2 binds HDAC6.
Westendorf et al. 2002 (Mol Cell Biol 22:7982, PMID 12391164): Runx2
(Cbfa1, AML-3) interacts with histone deacetylase 6 and represses
the p21(CIP1/WAF1) promoter. The abstract gives the interaction and
the repression, not an affinity, a stoichiometry, an occupancy or a
rate.

Reused stocks, nothing new. Nuclear RUNX2 is the pool of
l09_runx2_skp2, which SP7 pairing, the HEY1 hold, the SMAD6 OSE2
element, the BGLAP and COL1A1 promoters and SCF-SKP2 tagging draw
on, with its one policy there. Nuclear HDAC6 is the mobile pool of
l07_p300_sumo, shuttled in from the cytosolic enzyme of l01_hdac6
and captured by SUMO-p300, with its one policy there. The target is
the shared conditional CDKN1A slot of l07_noc2l, whose one policy is
in l07_taf3_reader and which p53, TAp63, FOXO3 alone, the
FOXO3:SMAD3:SMAD4 complex and FOXO1 already compete for.

Model. One RUNX2 takes one nuclear HDAC6 into a reversible pair.
The pair then takes a vacant CDKN1A slot with the open-chromatin
gate, and that state writes nothing; release returns the slot and
the pair. So the repression the paper reports acts by occupying the
same allocation the activators need, not by a separate mechanism.

Which partner limits, and what sees it. Both are conditional. RUNX2
arrives only in an osteoblast-like cohort and HDAC6 only once the
cytosolic enzyme is shuttled in, so the smaller of the two limits
the pair, and at promoter scale the 0.001 U of slots limits the
occupancy. Each pair is one RUNX2 withheld from SP7 pairing, the
SMAD6 element and the BGLAP and COL1A1 promoters, and out of reach
of SKP2 until release, and one HDAC6 withheld from the SUMO-p300
capture. Each slot taken is one denied to p53, TAp63 and the FOXO
routes, so p21 message and protein fall and the CDK inhibition that
follows weakens: a factor that drives bone genes also holds the
cell-cycle brake shut. Sum the vacant, silenced and the other
occupied states for the slot.

Assumed. A 1:1 pair and one pair per slot, with the 1/(U T) contact
and 2 T residence used for other nuclear pairs and promoter
contacts. Treating the occupied slot as wholly silent is an upper
bound on the measured repression. No deacetylase reaction is given
to the bound HDAC6: its nuclear substrates are not resolved here,
which is unknown rather than zero, so the complex acts by occupancy
alone. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_noc2l as p
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_p300_sumo import nuclear as hdac6
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_runx2_skp2 import nuclear as runx2
from runs.nuclear_inventory import cell, nucleus


class RunxHdacPairing(NucleosomeContact):
    source = (
        "R-HSA-9008389; PMID 12391164: Runx2 interacts with HDAC6. "
        "Assume a 1:1 pair, 1/(U T) contact and 2 T residence, as for "
        "other nuclear pairs. No measured affinity."
    )


class SilentP21Slot(PromoterBinding):
    source = (
        "PMID 12391164: the complex represses the p21 promoter. One pair "
        "per slot. Borrow the open-dependent 1/(U T) encounter and 2 T "
        "residence of the other CDKN1A contacts. The silenced slot "
        "writes nothing, an upper bound."
    )


pair, silenced = states = tuple(cell.stock(nucleus, key, U) for key in (
    "runx2_hdac6", "cdkn1a_runx2_hdac6",
))
# Nuclear RUNX2, nuclear HDAC6 and the CDKN1A slot each keep their one
# policy, in l09_runx2_skp2, l07_p300_sumo and l07_taf3_reader. Release
# and slot binding draw the pair, owned here; the silenced slot is
# drawn only by its own release.
parts: tuple[Component, ...] = (
    RunxHdacPairing(reader=hdac6, free=runx2, bound=pair).named("l04_runx2_hdac6_pairing"),
    SilentP21Slot(free=pair, vacant=p.vacant, bound=silenced, opened=ac.opened,
                  closed=ac.closed).named("l04_cdkn1a_runx2_hdac6_contact"),
    RemodelerAccess(pool=pair).named("l04_runx2_hdac6_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
