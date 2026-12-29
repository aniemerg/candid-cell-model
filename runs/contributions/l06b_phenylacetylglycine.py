"""The glycine branch of phenylacetyl-CoA, the one humans mostly do not take.

R-HSA-9971063, "GLYAT-like proteins transfer glycine to phenylacetyl-CoA",
in Conjugation of carboxylic acids, with GLYATL1 and GLYATL3 as the
catalyst group. Both halves of this reaction are in the cell and have never
been joined. l10_glyatl1 holds the GLYATL1 cohort and the matrix
phenylacetyl-CoA pool and uses them for the other acceptor, making
phenylacetylglutamine, and says it keeps that activity separate from
GLYAT's. l03_glyat holds GLYAT, the glycine conjugation equation and the
ceiling on matrix glycine, and uses them on isovaleryl-CoA, saying in turn
that it keeps GLYATL1's glutamine activity separate. Each module declined
the other's half. This is the reaction that needs both.

The question in two parts. What limits this step: the thioester, which is
now genuinely contested, because the glutamine route of l10_glyatl1 draws
on the same phenylacetyl-CoA and under the ceiling that pool now carries
the two acceptors divide it; and matrix glycine, which GLYAT's isovaleryl
conjugation and ALAS1 also take, under the ceiling l03_glyat declares.
Above both, the enzyme cohort, which is conditional and starts empty in its
owner's file. How it affects the next use of the product: one CoA is
released to the matrix pool l03_pdk4 owns, where pyruvate dehydrogenase and
the other thioester users take it, and the conjugate itself is an excretory
end point that nothing here consumes, so the C8 ring leaves the cell's
accounting as a count rather than a feed. The reverse flux keeps that from
being a one-way sink when CoA is abundant.

Why the glycine branch matters even though it is minor in people: it is the
same enzyme and the same thioester, so the two acceptors compete directly.
Whatever glycine takes, glutamine does not, and the comparison between the
two conjugates at fixed enzyme is the readout this makes possible.

Evidence
- The event's references, PMID 7802672 and PMID 22475485, on human
  GLYAT-family acyltransferases and the GLYATL1 substrate pairs; PMID
  22475485 is the one l10_glyatl1 already cites for its own substrate
  assignment. The content used is the reaction the event names, glycine
  onto phenylacetyl-CoA by this family.
- l03_glyat owns the GlycineConjugation equation, its mass-action
  approximation despite reported cooperativity, its 1 per cent reverse
  coefficient and the matrix glycine ceiling. Its component is reused
  unchanged, so the glycine chemistry has one definition in the cell.
- l10_glyatl1 owns the enzyme cohort, its supply and loss, and the
  phenylacetyl-CoA pool. Nothing of that is redeclared.

Measured, borrowed, assumed
- Measured: that the GLYAT family conjugates glycine to acyl-CoA
  thioesters, and that phenylacetyl-CoA is among the substrates of this
  group.
- Borrowed: the whole equation and its reverse coefficient from l03_glyat;
  the GLYATL1 cohort, the thioester pool and the matrix glycine and CoA
  pools from their owners.
- Assumed, and the one value with a reason behind its size: a tenth of the
  forward coefficient the glutamine route uses on the same thioester. In
  humans and other primates phenylacetate is excreted overwhelmingly as
  the glutamine conjugate, while the glycine conjugate is the major form
  in most other mammals, so the ordering is well supported even though no
  pair of constants for one human enzyme is carried here. A tenth encodes
  "minor in this species" and nothing finer, and it is the first value to
  replace; a measured ratio would change how much of the thioester each
  acceptor gets, which is the whole comparison.
- Enzyme assignment: the event names GLYATL1 and GLYATL3, and this cell
  has a GLYATL1 cohort and a GLYAT cohort but no GLYATL3. The GLYATL1
  cohort is read here because it is the one the event names and the one
  that already has this thioester; GLYAT keeps its own substrate in
  l03_glyat. So one cohort now carries two acceptors, which is what a
  family member with overlapping specificity does, and GLYATL3 is absent
  rather than assumed equivalent.
- Compartment: matrix, following both owners, which place this hepatic
  conjugation there on the liver mitochondrial activity l10_glyatl1 cites.

Material
One phenylacetyl group and one glycine go in, one conjugate and one CoA
come out, and the reverse cycle returns them; the enzyme is retained and
nothing here supplies or retires it. Every pool involved but the conjugate
belongs to another owner and keeps its supply, loss and ceiling there.

Change made in another owner's file: l10_glyatl1 now shares the matrix
phenylacetyl-CoA pool, which its glutamine transfer and this glycine
transfer both spend, and a pool two components spend needs one ceiling,
declared with the stock. No import of this module is added there.

Comparison, once execution returns: supply phenylacetyl-CoA, glycine,
glutamine and a GLYATL1 cohort, and follow both conjugates, the thioester,
free CoA and the glycine that GLYAT's isovaleryl route and ALAS1 also want.
The split between the two conjugates at equal acceptor amounts is the
species statement this encodes; vary the tenth to see how much of it is
that assumption.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_glyat import GlycineConjugation
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l10_glyatl1 import active, donor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class PhenylacetylGlycination(GlycineConjugation):
    source = (
        "Reactome R-HSA-9971063 with PMID 7802672 and PMID 22475485 on the "
        "GLYAT-family transfer of glycine to phenylacetyl-CoA. Reuse "
        "l03_glyat's equation, its mass-action approximation and its 1 per "
        "cent reverse coefficient unchanged. Assume a tenth of the forward "
        "coefficient the glutamine route uses on this same thioester, "
        "because primates excrete phenylacetate mainly as the glutamine "
        "conjugate while most other mammals use glycine; the ordering is "
        "supported and the factor is not. The enzyme is read and retained "
        "and is the cohort l10_glyatl1 supplies, so one cohort now serves "
        "two acceptors. GLYATL3, also in the catalyst group, is absent "
        "from this cell and is not assumed equivalent."
    )


# One new stock, the excreted conjugate. The enzyme, the thioester, the
# glycine and the CoA all belong to l10_glyatl1, l03_aadat and l03_pdk4.
conjugate = cell.stock(matrix, "phenylacetylglycine", U)
parts: tuple[Component, ...] = (
    PhenylacetylGlycination(enzyme=active, ester=donor, amino=glycine, conjugate=conjugate,
                            free=coa, forward=0.1 / (U * U * T),
                            reverse=0.001 / (U * U * T)).named("l06b_phenylacetylglycine_transfer"),
)
start: dict[Stock, Quantity] = {conjugate: 0 * U}
