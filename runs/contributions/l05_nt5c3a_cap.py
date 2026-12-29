"""R-HSA-109449. The second substrate of NT5C3A: what limits CMP
removal is the decapping product competing for the same enzyme.

l11_nt5c3a already hydrolyses cytosolic CMP to cytidine with this
enzyme, using the measured CMP Km of 66 micromolar (PMID 15968458,
Amici et al., Cell Mol Life Sci 2005) and 80 micromolar at 37 C
(PMID 24603684, Monecke et al., PLoS ONE 2014), mapped at 100
micromolar per U to a 0.8 U midpoint, and it hands the cytidine to
UCK1 salvage and the CMP to CMPK1. What it left out is the other
activity in the same entry.

UniProt Q9H0P0, the recommended name itself: cytosolic 5'-nucleotidase
3A is also the 7-methylguanosine phosphate-specific 5'-nucleotidase,
EC 3.1.3.91, with specific activity toward CMP and m7GMP and CMP as
the apparent preferred substrate (PMID 15968458). Monecke et al.
(PMID 24603684) measured both on the same enzyme at 37 C: Km 15
micromolar for m7GMP against 80 for CMP, so the cap product binds
about five times more tightly. The enzyme is a monomer with one
magnesium site (Asp88 the nucleophile, Asp90 the proton donor,
PMID 17405878, Wallden et al.), so the two substrates compete for one
active site.

Step added: m7GMP from the DcpS decapping of l04_dcps is hydrolysed
by that same enzyme to 7-methylguanosine, the pool l04_nt5c3b fills,
releasing one phosphate. Both branches now carry the competitive
form, each substrate raising the other's apparent Km by its own
measured constant, with the midpoints 0.15 U and 0.8 U from the two
Km values under the 100 micromolar per U mapping that l11_nt5c3a
established. The CMP branch there is given its m7GMP term in the same
change, since its result depends on it.

What this changes: a cell turning over capped messages diverts
NT5C3A from CMP, so CMP stays available to CMPK1 for CDP and CTP
while cytidine salvage through UCK1 and export through CNT1 fall;
conversely a CMP load slows cap-product clearance. The m7GMP taken
here is m7GMP that NT5C3B (l04_nt5c3b) does not hydrolyse and that
the ALKBH6 cap salvage of l07_alkbh6 does not recover, and the two
paralogues now share one cap pool with measured constants, NT5C3B at
a reported Km near 8 micromolar against 15 here. Switching the enzyme
off is the comparison the disease suggests: pyrimidine 5'-nucleotidase
deficiency raises erythrocyte pyrimidine nucleotides.

Also fixed at its source: the m7GMP share in l07_alkbh6 was left at
the default two unit demands and the cap pool now has three, counting
NT5C3B, ALKBH6 salvage and this route, so its ceiling is raised there.

Absorbed or unresolved: no kcat is reported for either substrate, so
both branches keep the 1/T turnover per enzyme of l11_nt5c3a and the
entry's statement that CMP is the preferred substrate is not expressed
as a rate difference, only the measured Km ratio is used; a measured
kcat pair would replace that. Magnesium and water are buffered and the
active-site residues are not resolved. The reticulocyte isoform
pattern of the entry is not represented, and UMP is not added as a
third substrate since the entry names only CMP and m7GMP.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_dcps import m7gmp
from runs.contributions.l04_nt5c3b import m7g
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nt5c3a import enzyme


class MethylGmpRemoval(Component):
    source = (
        "UniProt Q9H0P0 with PMID 24603684: Km 15 micromolar for "
        "m7GMP and 80 for CMP on the same enzyme at 37 C, and PMID "
        "17405878 for the single magnesium active site that makes them "
        "compete. Midpoints 0.15 U and 0.8 U under the 100 micromolar "
        "per U mapping of l11_nt5c3a, whose 1/T turnover per enzyme is "
        "borrowed unchanged. Competitive form: CMP raises the apparent "
        "m7GMP midpoint in proportion to its own. Water buffered, "
        "magnesium permissive. One phosphate per nucleoside released."
    )
    enzyme: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cap_half = parameter(0.15 * U, within=(0.001, 1000))
    competitor_half = parameter(0.8 * U, within=(0.001, 1000))
    cleave = cycle(
        rate=turnover * enzyme * cap
        / (cap + cap_half * (1 + competitor / competitor_half)),
        per_cycle=[move(1, cap, nucleoside), form(1, pi)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    MethylGmpRemoval(enzyme=enzyme, cap=m7gmp, nucleoside=m7g, competitor=cytosolic_cmp,
                     pi=phosphate_c).named("l05_nt5c3a_m7gmp_hydrolysis"),
    # No new stock. The cap pool keeps the one policy of l07_alkbh6,
    # whose ceiling this change raises; CMP keeps the one in
    # l11_nt5c3a; 7-methylguanosine and phosphate are only formed here.
)
start: dict[Stock, Quantity] = {}
