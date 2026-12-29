"""CYB5R3 reduces nitrite to NO, and cytoglobin takes it straight back off.

GP-P00387-0006809 is the human GO annotation CYB5R3 P00387, GO:0006809
nitric oxide biosynthetic process, IDA from PMID 24500710, with
GO:0050421 nitrite reductase (NO-forming) activity from the same study.

The exact intermediate that connects it to the next flux is nitric
oxide. That stock already exists and already has a consumer: l02_cygb
declares `nitric_oxide` and dioxygenates it to nitrate on oxygenated
cytoglobin, one nitrate per NO and one oxygen per nitrate from the
shared cytosolic oxygen pool. Until now nothing in this cell produced
NO, so that consumer had only an external pulse to work on. This file
supplies the production step from the annotated activity, and the NO it
makes is spent by cytoglobin, draws on the shared oxygen pool through
it, and raises nitrate.

Coupled exchange and competing demands. Nitrite reduction to NO is a
one-electron reaction: NO2- plus one electron and two protons gives NO
and water. The electron comes from the reduced cytochrome b5 that
CYB5R3 maintains, so each NO formed here converts one ferrous b5 to
ferric, and l03_mtarc2's existing reductase step regenerates it by
spending one NADH per two carriers. The same ferrous pool is what
mARC2 uses to reduce N-omega-hydroxy-L-arginine back to arginine, so
this step and that one now compete for the carrier and, through it, for
NADH, which is the competing demand the claim asks for. Protons and
water are buffered, as elsewhere in this cell.

Compartment, stated as an approximation. The annotation's localization
lead for isoform 1 is the ER membrane, while the only CYB5R3 and
cytochrome b5 cohorts in this cell are the ones l03_mtarc2 declares with
outer mitochondrial membrane labels. Declaring a second cohort of the
same protein would double its abundance and split ownership of its
supply and loss, so this file reads the existing stocks and records the
mismatch instead: when an ER b5/b5R pair is added, this component should
read that pair, and nothing else here would change. l03_mtarc2 keeps
ownership of CYB5R3's synthesis, degradation and starting amount; the
hepatocyte half-lives of 94.5 and 95.5 h (Mathieson et al. 2018, PMID
29449567, Data 2 row 1109, non-dividing cells, gene level) are recorded
for context only and are not mapped onto T or added as a second loss.

Values. Measured: the activity and its direction (PMID 24500710, IDA).
Assumed: the 0.5/(U U T) coefficient, a placeholder on the scale of this
cell's other one-electron transfers, since no physiological turnover
number is reported for nitrite; and a 0.5 U cytosolic nitrite pool,
declared and owned here as an illustrative substrate pulse rather than a
concentration, with no synthesis, since dietary and nitrate-reductive
nitrite supply is outside this cell. With the nitrite pool or the
ferrous carrier empty the step is silent, so it is conditional on both.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_cygb import nitric_oxide
from runs.contributions.l03_mtarc2 import ferric, ferrous, reductase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NitriteReduction(Component):
    source = (
        "P00387 GO:0050421 nitrite reductase (NO-forming) activity and "
        "GO:0006809 nitric oxide biosynthetic process, both IDA from PMID "
        "24500710. Measured: the activity and the direction, nitrite to "
        "NO. One electron per NO, taken from reduced cytochrome b5 and "
        "returned to the ferric carrier, which l03_mtarc2's reductase step "
        "re-reduces with NADH; protons and water buffered. Assumed: the "
        "0.5/(U U T) coefficient, since no physiological turnover number "
        "is reported, and that the enzyme acts on free nitrite without a "
        "distinct bound state. The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(0.5 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=reduction * enzyme * donor * substrate,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, acceptor)],
        publish_extent=True,
    )


nitrite = cell.stock(cytosol, "nitrite", U)
parts: tuple[Component, ...] = (
    NitriteReduction(enzyme=reductase, donor=ferrous, acceptor=ferric, substrate=nitrite,
                     product=nitric_oxide).named("l11b_cyb5r3_nitrite_reduction"),
)
start: dict[Stock, Quantity] = {nitrite: 0.5 * U}
