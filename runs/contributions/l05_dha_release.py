"""R-HSA-2066779. The peroxisome finishes making DHA and then keeps
it: l10_dha says so in its own words, "DHA export omitted".

That module runs one peroxisomal beta-oxidation turn on imported
C24:6 n-3 CoA and ends at peroxisomal DHA-CoA, which nothing takes.
Meanwhile the cytosolic free docosahexaenoate of l11_alox12 is what
ALOX12 turns into maresin precursors (l10_alox12_maresin) and ALOX15
into protectin precursors (l10_alox15_protectin), and it arrives from
nowhere. This file joins the two: the thioester is hydrolysed and the
free acid leaves the peroxisome.

Enzyme. Reactome gives this conversion no catalyst, so the choice is
an assumption. ACOT8 is the cell's peroxisomal acyl-CoA thioesterase
(l12_acot8, O14734), reported to have broad chain specificity and to
be inhibited by free CoASH (PMID 11673457, recombinant mouse PTE-2,
whose direction l12_acot8 borrows; PMID 9153233 and 9299485 for
straight-chain ester hydrolysis by the human enzyme). DHA at 22:6 is
a long-chain straight substrate within that reported range, so the
same component is reused unchanged rather than a new thioesterase
declared. PMID 18538142 is the event's reference.

What limits the step: peroxisomal DHA-CoA from the beta-oxidation
turn, the ACOT8 cohort, which the generic long-chain acyl-CoA pulse
of l12_acot8 draws on at the same time, and free CoASH, which
inhibits the enzyme and which the same beta-oxidation turn keeps
releasing. So a peroxisome busy shortening other acyl-CoAs both
competes for the thioesterase and raises the CoASH that slows it.

What the product changes next: each hydrolysis frees one CoASH into
the shared peroxisomal pool that ACAA1 thiolysis in l10_dha also
needs, and one DHA, which then crosses to the cytosolic pool that
ALOX12 and ALOX15 oxygenate and that ACSL4 and ACSL6 re-esterify. So
the specialized pro-resolving mediator routes stop being supplied by
an unexplained cohort and start depending on peroxisomal
beta-oxidation, on the thioesterase and on CoASH.

Absorbed or unresolved: the crossing of the peroxisomal membrane is
one lumped first-order step with no carrier and no energy cost;
whether DHA leaves as the acid, bound to a protein, or is
re-esterified outside is not resolved, and a carrier would replace
it. The peroxisomal free acid is kept as its own stock rather than
pooled with the generic long-chain acid of l12_acot8, since that
pool mixes chain lengths and this one is a defined species. Water
and protons are buffered as in l12_acot8. No rate is measured for
DHA-CoA, so the borrowed unit-input hydrolysis and an assumed 1/T
crossing stand. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l08_acot4 import coa
from runs.contributions.l10_dha import dha as dha_coa
from runs.contributions.l11_alox12 import dha as cytosolic
from runs.contributions.l12_acot8 import ThioesterHydrolysis, active
from runs.nuclear_inventory import cell


class DhaThioesterHydrolysis(ThioesterHydrolysis):
    source = (
        "PMID 11673457, 9153233 and 9299485 for broad straight-chain "
        "specificity of the peroxisomal thioesterase, applied to the "
        "22:6 species, which Reactome leaves without a catalyst. The "
        "inherited law keeps the l12_acot8 unit-input clearance, its "
        "1 U CoASH half-inhibition and its substrate allocation; this "
        "is the only route that draws peroxisomal DHA-CoA. One free "
        "acid and one CoASH per hydrolysis, water buffered."
    )


class PeroxisomalExport(Component):
    source = (
        "Assumed. One lumped 1/T crossing of the peroxisomal membrane "
        "for the free acid, the transit scale l10_dha and the other "
        "peroxisomal modules use, with no carrier, no energy cost and "
        "no back flux under an outward gradient."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    leave = flow(source=inside, target=outside, rate=transit * inside, publish_total=True)


acid = cell.stock(peroxisome, "peroxisomal_docosahexaenoate", U)
parts: tuple[Component, ...] = (
    DhaThioesterHydrolysis(enzyme=active, substrate=dha_coa, acid=acid,
                           coa=coa).named("l05_acot8_dha_coa_hydrolysis"),
    PeroxisomalExport(inside=acid, outside=cytosolic).named("l05_dha_peroxisomal_export"),
    # The peroxisomal acid has one draw, this export. DHA-CoA gets its
    # allocation from the inherited component, the ACOT8 cohort and the
    # CoASH pool keep theirs, and cytosolic DHA keeps its owner in
    # l11_alox12.
)
start: dict[Stock, Quantity] = {acid: 0 * U}
