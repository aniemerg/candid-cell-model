"""Put a FoxO-responsive ABCA6 element in the nucleus and take it, its
message and its ribosomes out of the shared pools.

Reactome R-HSA-9625092 "ABCA6 gene expression is stimulated by
FOXO1,FOXO3" (human release 99, BlackBoxEvent, in R-HSA-9615017
FOXO-mediated transcription of oxidative stress, metabolic and neuronal
genes).

Measured context. PMID 24028821 (Gai et al., Int J Biochem Cell Biol
2013) in the human endothelial line EA.hy926 and in human umbilical vein
endothelial cells: ABCA6 expression is FoxO-dependent, two functional
FoxO-responsive elements were identified in the ABCA6 promoter and
characterised, ABCA6 mRNA was suppressed by IGF-1, which phosphorylates
and inactivates FoxOs, and raised by a PI3K inhibitor, which does the
opposite. ABCA6 protein localised to an intracellular compartment,
probably Golgi. ABCA6 mRNA also responded to cholesterol loading and to
HMG-CoA reductase inhibitors. No occupancy, affinity, rate or copy
number is reported, so every constant here is borrowed or assumed.

What is deliberately left out. The paper anticipates a role in
intracellular lipid transport from the cholesterol responsiveness but
demonstrates no substrate, direction or stoichiometry, so no transport
flux is modelled: this file produces the protein and stops. The sterol
term is also left out, because the abstract reports responsiveness to
both cholesterol loading and HMG-CoA reductase inhibition without
giving the sign of either, and a guessed sign would propagate into the
l08_abcg1 and l04_abca1_ppara sterol work. Both are the obvious
additions once a direction is available. The Golgi membrane is not a
compartment in this cell, so the protein is counted in the cytosolic
inventory with its measured localisation recorded here instead.

Model. The two characterised elements are pooled into one effective
footprint, as l07_smad7_pai pools the three SERPINE1 elements, on a
0.001 U gene cohort matching the other promoters here. Occupancy is by
the shared nuclear FOXO3 of l04_foxo3, gated on open chromatin through
the l04_nkx28 contact, so one FOXO3 is held per occupied element. The
occupied element takes the l04_mnt share of existing Pol II completions,
the message decays and is translated through the shared free ribosome
pool of runs.contributions.translation, and the protein is removed by
first-order loss. Because a Translation already makes the protein, no
synthesis is added.

What another component sees. Nuclear FOXO3 is the shared quantity: the
same pool drives the catalase response in l04_foxo3, the CDKN1A site in
l07_foxo3_cdkn1a, G6PC in l07_foxo3_g6pc and the other FoxO targets, and
it is set by YWHAZ-assisted export in l04_foxo3, which is the IGF-1 and
PI3K dependence the paper measured: export FOXO3 and this element
empties, hold it in the nucleus and ABCA6 message rises. The element
therefore makes the nucleus-to-cytosol partition of FOXO3 visible in a
second output, and the message and its ribosomes draw on the same Pol II
completion share and free ribosome pool as every other transcript here.
Free FOXO3, the Pol II allocation and the ribosome pool keep the one
policy each already published with their owners (l01_pax7, accessibility
and translation); the element states declared here have a single draw
apiece and carry none.

Compare matched runs with FOXO3 held in the nucleus and with it exported
on YWHAZ, following abca6_mrna, abca6, inducible_cat_rna and the free
ribosome pool. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, transcription as tx, translation as tr
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Abca6Element(PromoterBinding):
    source = (
        "PMID 24028821 identified and characterised two FoxO-responsive "
        "elements in the human ABCA6 promoter. Pool them into one "
        "effective footprint holding one FOXO3. Borrow the open-gated "
        "1/(U T) association and 0.5 T residence used for the FoxO "
        "contact at CDKN1A in l07_foxo3_cdkn1a. Occupancy was not "
        "measured; FOXO1 is not in this cell and is not substituted."
    )


class Abca6Output(mnt.MNTTemplate):
    source = (
        "PMID 24028821 gives the direction only. One mature ABCA6 RNA "
        "per allocated completion, from the same background share the "
        "other FoxO targets here use."
    )


element = cell.stock(nucleus, "abca6_foxo_element", U)
occupied = cell.stock(nucleus, "abca6_foxo_element_foxo3", U)
message, inactive, engaged, protein = (cell.stock(cytosol, key, U) for key in (
    "abca6_mrna", "inactive_abca6_mrna", "abca6_ribosomes", "abca6",
))
parts: tuple[Component, ...] = (
    Abca6Element(free=foxo3, vacant=element, bound=occupied,
                 opened=ac.opened, closed=ac.closed).named("l04b_abca6_foxo_contact"),
    Abca6Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message).named("l04b_abca6_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_abca6_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=protein).named("l04b_translate_abca6"),
    degradation(protein, 0.1 / T,
                source="No ABCA6 half-life is available; borrow the 10 T membrane protein "
                       "lifetime used elsewhere here, to be replaced by a measurement."),
)
# One gene cohort at the scale used for the other promoters in this cell.
start: dict[Stock, Quantity] = {
    element: 0.001 * U, occupied: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, protein: 0 * U,
}
