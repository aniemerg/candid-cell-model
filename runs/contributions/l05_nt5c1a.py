"""R-HSA-109380, isolated NT5C1A dCMP pulse.

The combined cell uses the competing-substrate model in l10_nt5c1a.
For the original isolated dCMP comparison, replace l10_nt5c1a.reaction
with dcmp_only; the enzyme stock, supply and retirement are shared.

UniProt Q9BXI3, cytosolic 5'-nucleotidase 1A (cN-IA): hydrolyses
ribonucleoside and deoxyribonucleoside monophosphates to the
nucleoside and phosphate; AMP is the major substrate and it also
hydrolyses dCMP and IMP; cytoplasmic; highly expressed in skeletal
muscle with intermediate levels in heart, brain, kidney and pancreas;
Mg2+ cofactor, pH optimum 7.0. Activity regulation, the whole
comment: activated by ADP (PubMed 11133996, Hunsucker et al.;
PubMed 8967393, Skladanowski et al.).

Measured kinetics, Hunsucker et al. (PMID 11133996), recombinant
human enzyme, no assay conditions given in the entry: Km 0.193 mM
for dCMP against 2.96 mM for AMP and 12.11 mM for IMP, with Vmax
18.1, 7.7 and 33.2 micromol/min/mg in the same order. Earlier AMP Km
values are 5.32 mM (PMID 7599155, Tavenier et al.) and 1.46 mM
(PMID 8967393). So of the three measured substrates dCMP is the one
with by far the lowest Km and a high Vmax, which is why the
pyrimidine branch of this event is the branch taken here.

What limits the step: free cytosolic dCMP, which l01_dctd deaminates
and l10_cmpk1 phosphorylates, the enzyme itself, which is
tissue-restricted and supplied only on request here, and ADP, whose
activation is the one regulation the entry records. What the product
meets next: deoxycytidine joins the cytosolic pool of l10_dck, where
deoxycytidine kinase phosphorylates it back to dCMP, so this closes a
substrate cycle that costs one ATP per turn and whose net direction
depends on the ADP level that activates the nucleotidase. Upstream of
that, dCMP spent here is dCMP that DCTD does not deaminate to dUMP,
so thymidylate synthesis and the dTTP balance of l01_dctd fall as the
nucleotidase rises, and one phosphate returns to the cytosolic pool
per hydrolysis.

Also fixed at its source: the cytosolic dCMP share in l10_cmpk1 was
left at the default two unit demands and dCMP now has four,
counting DCTD deamination, the two CMPK1 phosphoryl transfers and
this hydrolysis, so its ceiling is raised there.

The original isolated law borrows the 1 U half-saturation convention of
l06_nt5c and l04_nt5c3b. ADP activation is saturable, with an assumed
midpoint and basal activity. Magnesium and water are buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dcmp
from runs.contributions.l10_dck import dc
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nt5c1a import active as enzyme


class AdpActivatedHydrolysis(Component):
    source = (
        "UniProt Q9BXI3 with PMID 11133996 and PMID 8967393. Borrow "
        "the l06_nt5c cytosolic nucleotidase law: 1 U half-saturation "
        "and 1/T turnover per active enzyme, water implicit, metals "
        "permissive. Assume ADP activation is saturable, half of it at "
        "1 U ADP, with a basal half-rate without ADP and at most a "
        "doubling, since no activation constant is reported. One "
        "phosphate per nucleoside released; the enzyme is retained."
    )
    enzyme: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    basal = parameter(0.5, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    _activation = basal + (1 - basal) * activator / (half + activator)
    hydrolyze = cycle(
        rate=turnover * enzyme * _activation * nucleotide / (1 * U + nucleotide),
        per_cycle=[move(1, nucleotide, nucleoside), form(1, phosphate)],
        publish_extent=True,
    )


dcmp_only = AdpActivatedHydrolysis(
    enzyme=enzyme, activator=adp_c, nucleotide=dcmp, nucleoside=dc, phosphate=phosphate_c,
).named("l05_nt5c1a_dcmp_hydrolysis")
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
