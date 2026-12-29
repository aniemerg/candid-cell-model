"""R-HSA-8848215. Where the cholesterol arm starts: two acetyl-CoA
become acetoacetyl-CoA, which HMGCS1 was getting only from ketone
salvage.

l10_hmgcs1 condenses cytosolic acetoacetyl-CoA with acetyl-CoA to
HMG-CoA, under the SREBP2 control of l07_hmgcs1_sre and upstream of
the isoprenoid and sterol routes, and it owns the one allocation on
that acetoacetyl-CoA pool. The pool's only producer was l07_aacs,
which ligates CoA onto salvaged acetoacetate and says that further
cytosolic use is outside its step. ACAT2 is the thiolase that makes
it from acetyl-CoA, and it was not here. The event's references are
PMID 7911016 and PMID 9380443.

What limits the step: cytosolic acetyl-CoA, two per turn, from the
pool that NAA80 actin acetylation, the N-terminal acetyltransferases,
FASN and ACACB already draw on under the one allocation of l05_nata,
whose ceiling this change raises from four unit demands to five; and
the thiolase itself. What the product does next: every acetoacetyl-CoA
made here is one HMGCS1 can take to HMG-CoA, so sterol synthesis stops
depending on salvaged acetoacetate and starts depending on the acetyl
unit supply, which is the point of adding it. One CoA is released per
condensation to the pool the acetyltransferases return theirs to.

Absorbed or unresolved: the thiolase reaction is written in the
condensation direction only, as the event writes it, although the
enzyme runs both ways and favours thiolysis in vitro; a reversible
treatment would need a degradative context this file does not set up,
and the one-way form is the limiting case. ACAT1, the mitochondrial
thiolase of l03_acat1, is a separate enzyme on a separate pool and is
untouched. The rate is second order in acetyl-CoA, at a 0.5/(U² T)
coefficient standing for the cell's unit-input scale with two
substrate molecules, and no constant is taken from either reference;
protons and water are buffered. No abundance or half-life estimate
was supplied for ACAT2. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor as acetyl
from runs.contributions.l07_aacs import acetoacetyl_coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThiolaseCondensation(Component):
    source = (
        "Reactome R-HSA-8848215 with Q9BWD1 and PMID 7911016, 9380443. "
        "Two acetyl-CoA spent, one acetoacetyl-CoA and one CoA formed, "
        "the enzyme retained. Assume a 0.5/(U² T) coefficient, the "
        "cell's unit-input scale for a two-substrate condensation, "
        "linear in each in the dilute regime. Written in the "
        "condensation direction only. Protons and water buffered."
    )
    enzyme: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    condensation = parameter(0.5 / (U * U * T), nonnegative=True)
    condense = cycle(
        rate=condensation * enzyme * acetyl * acetyl,
        per_cycle=[spend(2, acetyl), form(1, product), form(1, coa)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_acat2", U)
parts: tuple[Component, ...] = (
    ThiolaseCondensation(enzyme=enzyme, acetyl=acetyl, product=acetoacetyl_coa,
                         coa=coa).named("l05_acat2_condensation"),
    # Acetyl-CoA keeps the one allocation of l05_nata, whose ceiling
    # this change raises; acetoacetyl-CoA keeps the one of l10_hmgcs1
    # and is only formed here; CoA keeps its owner.
    synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U, as for the other cytosolic thiolase steps."),
    degradation(enzyme, 0.1 / T, source="Assume a 10 T mean lifetime. No half-life estimate was supplied."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
