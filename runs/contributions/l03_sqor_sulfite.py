"""GP-Q9Y6N5-0070224. SQOR can hand its sulfane sulfur to sulfite.

PMID 22852582 (Jackson, Jorns and colleagues 2012, abstract read;
recombinant human SQOR with noncovalently bound FAD): cyanide, sulfite
or sulfide can act as the sulfane sulfur acceptor, giving thiocyanate,
thiosulfate or a putative H2S2. Oxidation of H2S with sulfite "is rapid
and highly efficient at physiological pH", a hundredfold better than
with sulfide, and thiosulfate is the major product in
glutathione-depleted cells or mitochondria. The authors propose that
sulfite is the physiological acceptor and that this reaction is the
predominant source of thiosulfate in mammalian tissues.

l01_sqor runs only the glutathione acceptor, which later work supports
(PMID 25725526), and thiosulfate reaches the matrix only the long way,
through ETHE1 making sulfite from persulfide and TST joining the two in
l03_tst. Here SQOR also oxidizes matrix sulfide with matrix sulfite
directly to thiosulfate, reducing one ubiquinone as before.

Another component sees the two acceptors compete for one SQOR pool,
one sulfide pool and the shared quinone, and sulfite drawn by SQOR as
well as by TST and the UCP5 and UCP6 carriers. When glutathione is
short, as l02_glrx2 allows, the sulfite route carries sulfide
oxidation and makes thiosulfate without a persulfide intermediate,
which is what the paper reports for glutathione-depleted mitochondria.
Thiocyanate and H2S2 are left out: the cell holds no cyanide pool, and
the sulfide-acceptor reaction is called unlikely in healthy people.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_sqor import active, sulfide
from runs.contributions.l03_ethe1 import sulfite
from runs.contributions.l03_tst import thio
from runs.contributions.l10_respiration import ubiquinol, ubiquinone


class SulfiteAcceptor(Component):
    source = (
        "PMID 22852582 gives kcat/Km for H2S of 2.9e7 per M per s with "
        "sulfite at pH 7. That is an efficiency, not a turnover, and the "
        "paper did not test glutathione, so the two acceptors cannot be "
        "weighted from it. Assume the same 1/(U^3 T) dilute coefficient "
        "as the glutathione arm of l01_sqor, which makes the split "
        "follow the amounts of sulfite and GSH. Bound FAD cycles and "
        "protons are buffered, as there."
    )
    enzyme: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * sulfur * acceptor * q,
        per_cycle=[spend(1, sulfur), spend(1, acceptor), spend(1, q),
                   form(1, product), form(1, qh2)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    SulfiteAcceptor(enzyme=active, sulfur=sulfide, acceptor=sulfite, product=thio,
                    q=ubiquinone, qh2=ubiquinol).named("l03_sqor_sulfite_acceptor"),
)
# Matrix sulfide and GSH keep their policies with their owner in
# l01_sqor, matrix sulfite its own in l03_ucp6, and the
# quinone pool in l10_etf. Illustrative: supply sulfide with and without
# matrix glutathione and compare thiosulfate with persulfide.
start: dict[Stock, Quantity] = {}
