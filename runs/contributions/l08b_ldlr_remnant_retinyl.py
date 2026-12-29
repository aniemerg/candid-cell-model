"""R-HSA-2424254. LDLR takes the remnant retinyl ester in, and it is cut.

l11_cm_retinyl secretes one retinyl ester allotment with each expanded
apoB48 particle and says in as many words that remnant uptake of the
exported ester is not coupled. This file couples it. The exported
tracer pool is the only extracellular retinyl ester in the cell, so it
is reused rather than a second one declared, and the particle unit here
stays the same one that file exports: one remnant carrying one ester
allotment, with no lipid mass assigned.

Direction and destination. The title of the record says cytosol, its
encoded output is CR:atREs in the early endosome, and the plasma
membrane is the third compartment. The encoded form is the one that can
be followed, so the ester arrives in an endosome and the cytosol is
reached only at the next step, which the record keeps separate.

Evidence by kind. Measured: PMID 11060341 (Yu et al. 2000, J Lipid Res)
followed rapid initial removal of chylomicron remnants by mouse liver
and found that hepatically localized apolipoprotein E is not required
for it. The Reactome summary names apoE as the LDLR ligand, from the
D'Ambrosio et al. 2011 review; the primary study it cites says locally
made apoE is not needed for the fast phase, so capture here is gated by
surface LDLR and the particle only, and no local apoE stock is required
for it. That is a reading of the cited evidence, not an assertion that
apoE is irrelevant: apoE carried on the particle is inside the particle
unit. The whole step is mouse, so it is borrowed for a human cell.
Borrowed: the rate. Capture reads the 1/T internalization constant of
the ReceptorSorting instance in l08_ldlr rather than setting its own,
so changing how fast LDLR internalizes there changes ester uptake here
as well. Assumed: the 1 U particle midpoint, from the unit-occupancy
convention used across these receptor files, and that one receptor
equivalent can bring in one particle per internalization time.

Receptor bookkeeping. Surface LDLR is read, not spent. l08_ldlr already
carries its receptor from the surface into the recycling pool and back
out through EndocyticRecycling, and it owns that cohort, its PCSK9
diversion and its return; moving it again here would count the same
receptor twice. So the recycled carrier is the one in l08_ldlr, and
PCSK9 shielding there reaches this cargo through the surface amount.

Hydrolysis. R-HSA-2404140 is the next step: the ester dissociates from
the remnant proteins and is cut to all-trans-retinol in the cytosol and
a fatty acid left in the endosome. The enzyme is an unknown here, not a
zero. Reactome states that no neutral retinyl ester hydrolase has been
characterised, that both neutral and acid activity are found in
endosome and microsome preparations from rodent liver (PMID 2793848
Harrison and Gad 1989, PMID 1856611 Gad and Harrison 1991), that
retinyl esters are hydrolysed in early endosomes (PMID 9925661 Hagen et
al. 1999, J774 macrophages), and that the way retinol reaches the
cytosol is not known. Because no protein can be named, this step
carries no enzyme stock and no active abundance: it is an effective
first-order cut of the endosomal ester at 1/T, the unit-input scale
used across these files, standing in for an unidentified hydrolase and
for the unknown translocation in one step. Replace it with a named
enzyme, its compartment and its turnover when one is established. Water
and protons are buffered, as elsewhere in this cell.

What changes and who sees it. The extracellular remnant pool falls and
the endosomal pool rises, then the endosomal pool falls as cytosolic
all-trans-retinol rises. That retinol is the l11_rbp1 pool: apo-RBP1
binds it, LRAT esterifies it back into the single retinyl ester store,
and that store is what l11_cm_retinyl exports again and what RPE65
draws, so this closes a retinoid cycle that was open at one end.
Retinol also feeds the RDH and ALDH1A routes toward retinoic acid. The
released acyl chain is treated as palmitate, the usual chylomicron
retinyl ester acyl group, and reaches the cytosolic palmitate pool of
l05_pnpla2 by an effective 1/T transit borrowed from the outer-leaflet
salvage of l06_plpp3; there ACSL1 and the FATP routes of l10_fatp1 and
l08_fatp4 compete for it. The emptied remnant is kept as its own
endosomal ledger entry with no further fate: apolipoprotein catabolism
is a separate event and is not included.

One cell, two tissues. The export route in l11_cm_retinyl is an
enterocyte and LDLR with PCSK9 in l08_ldlr is a hepatocyte, so in tissue
the particle leaves one cell and is cleared by another. Here both sit
in one inventory, which closes the material balance but is not a claim
that a cell re-imports its own particle. Uptake is in any case
conditional on that upstream state: with no SAR1B dispatch, no expanded
apoA-IV particles or no LRAT ester there is no remnant to take in.

Compare endosomal and extracellular remnant, cytosolic retinol, the
retinyl ester store and cytosolic palmitate at matched LRAT as surface
LDLR varies, including with PCSK9 raised. Count the retinoid through
the exported tracer, the endosomal ester, free and RBP1-bound retinol
and the ester store, and one palmitate and one emptied remnant per cut.
Implemented, not exercised.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions import l08_ldlr as ldlr
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l11_cm_retinyl import exported
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RemnantCapture(Component):
    source = (
        "R-HSA-2424254, with the encoded early-endosome destination "
        "taken over the title's cytosol. PMID 11060341 for rapid "
        "removal without hepatic apoE, in mouse. Read the l08_ldlr "
        "internalization constant rather than setting one, assume a "
        "1 U particle midpoint and one particle per receptor "
        "equivalent per internalization time, and leave the receptor "
        "to l08_ldlr, which already cycles it."
    )
    receptor: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    efficiency = parameter(1, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    capture = cycle(
        rate=(efficiency * ldlr.sorting.uptake * receptor * outside / (midpoint + outside)),
        per_cycle=[move(1, outside, endosome)],
        publish_extent=True,
    )


class RemnantEsterHydrolysis(Component):
    source = (
        "R-HSA-2404140. No neutral retinyl ester hydrolase has been "
        "identified (PMID 2793848, PMID 1856611, PMID 9925661, all "
        "rodent), and the route of retinol to the cytosol is unknown, "
        "so this is an effective cut with no enzyme stock rather than a "
        "named catalyst at zero. Use the 1/T unit-input scale of the "
        "neighbouring files. One ester allotment per particle gives one "
        "retinol, one acyl chain and one emptied remnant. The acyl "
        "chain is taken as palmitate and reaches the cytosol by an "
        "effective 1 T transit borrowed from l06_plpp3; neither the "
        "hydrolysis rate nor that transit is measured."
    )
    endosome: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    emptied: Stock = reads_amount(U)
    cytosolic_acid: Stock = reads_amount(U)
    cleavage = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    cut = cycle(
        rate=cleavage * endosome,
        per_cycle=[spend(1, endosome), form(1, alcohol), form(1, acyl), form(1, emptied)],
        publish_extent=True,
    )
    release = flow(source=acyl, target=cytosolic_acid, rate=transit * acyl, publish_total=True)


# Declared here with their starting amounts. Endosomal species are
# labelled under the cytosol handle, the convention l08_ldlr and
# l06_apobr already use for internal receptor and cargo pools. All
# three start empty, a cleared endosome in this scenario.
endosome = cell.stock(cytosol, "early_endosome_cr_atres", U)
acyl = cell.stock(cytosol, "early_endosome_remnant_fatty_acid", U)
emptied = cell.stock(cytosol, "emptied_chylomicron_remnant", U)
parts: tuple[Component, ...] = (
    RemnantCapture(receptor=ldlr.surface, outside=exported,
                   endosome=endosome).named("l08b_ldlr_remnant_capture"),
    RemnantEsterHydrolysis(endosome=endosome, alcohol=retinol, acyl=acyl, emptied=emptied,
                           cytosolic_acid=palmitate).named("l08b_remnant_ester_hydrolysis"),
)
start: dict[Stock, Quantity] = {endosome: 0 * U, acyl: 0 * U, emptied: 0 * U}
