"""Salicylate glycine conjugation on the matrix GLYAT pool l03_glyat owns.

R-HSA-159574, conjugation of salicylate with glycine to salicylurate.
The event lists GLYATL1 and GLYATL3 as candidate catalysts, but both of
its own references place this acyl group on the glycine-specific
mitochondrial transferase instead. Webster, Siddiqui, Lucas, Strong and
Mieyal 1976, J Biol Chem 251(11):3352-8, PMID 931988, separated human
and rhesus liver mitochondrial acyl-CoA:glycine and acyl-CoA:L-glutamine
N-acyltransferases and found that an acyl-CoA substrate for one does not
serve the other, with the glutamine enzyme taking phenylacetyl-CoA and
indoleacetyl-CoA. Mawal and Qureshi 1994, Biochem Biophys Res Commun
205(2):1373-9, doi:10.1006/bbrc.1994.2817, PMID 7802672, purified the
human liver mitochondrial glycine transferase to homogeneity and measured
salicyl-CoA directly. So salicyl-CoA is given to the GLYAT pool
l03_glyat owns and not to the GLYATL1 glutamine route in l10_glyatl1.

Measured relative activity. On that one purified human preparation the
Km values were benzoyl-CoA 57.9, salicyl-CoA 83.7, isovaleryl-CoA 124
and octanoyl-CoA 198, with Vmax 17.1, 10.1, 7.64 and 3.3 micromol/min/mg.
The paper prints the Km in mM, which for an acyl-CoA is almost certainly
micromolar; only the ratio is used here, so that ambiguity does not reach
the code. Salicyl-CoA over isovaleryl-CoA in Vmax/Km is
(10.1/83.7)/(7.64/124) = 1.96, and in the dilute sub-Km limit l03_glyat
works in, that specificity ratio is what scales a mass-action
coefficient. The isovaleryl branch there carries 1/(U**2 T), so this
branch carries 1.96/(U**2 T) and keeps the family's 1 percent reverse
convention at 0.0196/(U**2 T). Measured ratio on a human enzyme,
borrowed unit scale, assumed reverse fraction.

What another component sees. Salicyl-CoA competes with isovaleryl-CoA
(l03_glyat) and phenylacetyl-CoA (l03_phenylacetylglycine) for the same
active GLYAT and for the same matrix glycine, which is allocated by the
Access policy l03_glyat already placed on that pool, so a salicylate
dose withholds glycine from those conjugates and from ALAS1. Each
conjugation returns one CoA to the matrix pool l03_pdk4 owns, which PDH
spends, so clearing sequestered salicyl-CoA gives CoA back rather than
consuming it. The amino acid acceptor Km is above 10 mM in PMID 931988
while the preferred acyl-CoA sits in the micromolar range, which is why
glycine and not the thioester is written as the limiting partner here.

Not implemented, and stated rather than hidden. PMID 931988 also reports
that acyl-CoA substrates of one transferase inhibit the other, so
salicyl-CoA should slow the GLYATL1 glutamine route in l10_glyatl1. That
cross-inhibition is qualitative in the monkey enzyme with no reported
constant, and it belongs to that module's owner, so it is left out.
Salicyl-CoA supply, an ATP-dependent ligation that is itself the step
sequestering CoA, is not modeled; the donor starts at 0 U because no
salicylate dose is specified, which is not a claim that it is absent.
Implemented and parsed only, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_glyat import active, coa, glycine
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class SalicylTransfer(Component):
    source = (
        "PMID 7802672 salicyl-CoA against isovaleryl-CoA on the same "
        "purified human mitochondrial transferase. Mass action in the "
        "dilute limit as in l03_glyat rather than a subclass, because the "
        "family's subclasses do not override the inherited coefficients. "
        "Saturating enzyme metal is not involved; protons are buffered."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    forward = parameter(1.96 / (U * U * T), nonnegative=True)
    reverse = parameter(0.0196 / (U * U * T), nonnegative=True)
    attach = cycle(
        rate=forward * enzyme * ester * amino,
        per_cycle=[move(1, ester, free), move(1, amino, conjugate)], publish_extent=True,
    )
    recover = cycle(
        rate=reverse * enzyme * conjugate * free,
        per_cycle=[move(1, free, ester), move(1, conjugate, amino)], publish_extent=True,
    )


donor = cell.stock(matrix, "salicyl_coa", U)
conjugate = cell.stock(matrix, "salicyluric_acid", U)
route = SalicylTransfer(
    enzyme=active, ester=donor, amino=glycine, conjugate=conjugate, free=coa,
).named("l10_salicylurate_transfer")
parts: tuple[Component, ...] = (route,)
# No enzyme supply or loss here: l03_glyat owns active GLYAT synthesis and
# degradation, and this branch only adds a donor to it. Urinary removal of
# salicylurate is outside this cell, so the conjugate accumulates.
start: dict[Stock, Quantity] = {donor: 0 * U, conjugate: 0 * U}
