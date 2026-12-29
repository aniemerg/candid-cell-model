"""R-HSA-1483197. PGP finally has a consumer, so the cell can make its
own phosphatidylglycerol instead of being handed it.

l10_pgs1 commits inner-membrane CDP-DAG and glycerol 3-phosphate to
phosphatidylglycerophosphate and then says exactly what is missing:
"PGP waits for PTPMT1 (R-HSA-1483197), which is not in the cell yet.
Until then PGP only accumulates, so the enzyme starts empty as an
optional cohort. Give it 1 U and 0.05 U/T once PGP has a consumer."
This file is that consumer, and it makes that change in l10_pgs1 too.

Zhang et al., Cell Metab 13:690 (2011), PMID 21641550, the event's
one reference, in mice and in vitro: PTPMT1 is a mitochondrial
protein tyrosine phosphatase that dephosphorylates PGP; cells lacking
it accumulate PGP and lose phosphatidylglycerol, cardiolipin falls
sharply and catalytically active PTPMT1 partly restores it, which the
authors read as PTPMT1 being the mammalian PGP phosphatase. The work
is mouse and in vitro; the human protein is Q8WUK0 and conservation
is assumed, as Reactome assumes in assigning this reaction.

Enzyme and form: one matrix-facing PTPMT1 equivalent, read and
retained, removing one phosphate from PGP and leaving PG. Product:
the cell's one PG species, the 16:0/18:1 pool of l01_serac1. That
assignment is the cell's standing convention rather than a result,
since CDP-DAG here carries no resolved acyl chains and l03_tafazzin
already assumes 34:1 PG, so a chain-resolved CDP-DAG would replace
it.

What the changed form reaches, and it is most of the mitochondrial
phospholipid work in this cell: PG from this step is drawn by CRLS1
cardiolipin formation and by the SERAC1 chain exchange that makes PG
36:1 (l01_serac1), by tafazzin transacylation onto LPA (l03_tafazzin)
and by the two PNPLA8 hydrolysis branches (l05_pnpla8_pg,
l05_pnpla8_pg_sn1), five unit demands on one pool. Until now every
one of them ran on a seeded PG pulse. With PGS1 switched on and this
phosphatase present, that pool is fed by CDP-DAG, glycerol
3-phosphate and the matrix phosphate balance, so cardiolipin output
becomes a question about supply rather than about the size of a
pulse, which is the comparison the 2011 paper reports from the other
direction.

Absorbed or unresolved: the released phosphate joins the matrix pool
of l10_respiration without a transport step, as l03_nt5m does. The
inner-membrane topology, the enzyme's reported tyrosine-phosphatase
fold and any protein substrate are not modeled, nor is the
mitochondrial morphology or respiration phenotype of the knockout;
only the lipid step is taken. No rate, Km or copy number is reported
in a usable form, so the turnover borrows the unit-input scale of the
CRLS1 and PGS1 family and the supply and lifetime match CRLS1.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_serac1 import pg34
from runs.contributions.l10_pgs1 import pgp
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PgpDephosphorylation(Component):
    source = (
        "PMID 21641550: PTPMT1 dephosphorylates PGP and its loss makes "
        "PGP accumulate while PG falls. No rate or Km is reported in a "
        "form that maps to U and T, so borrow the 1/(U T) unit-input "
        "scale of the inner-membrane CRLS1 and PGS1 steps, linear in "
        "substrate in the dilute regime. One phosphate released per PG, "
        "water buffered, the enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[move(1, substrate, product), form(1, pi)],
        publish_extent=True,
    )


enzyme = cell.stock(matrix, "active_ptpmt1", U)
parts: tuple[Component, ...] = (
    PgpDephosphorylation(enzyme=enzyme, substrate=pgp, product=pg34,
                         pi=phosphate).named("l05_ptpmt1_pgp_dephosphorylation"),
    # PGP keeps the one policy of l10_pgs1, which declared it against
    # this arrival, and PG keeps the share of l01_serac1. Only the
    # enzyme is declared here.
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced delivery at 1 U, as for CRLS1."),
    degradation(enzyme, 0.05 / T, source="Borrow the CRLS1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
