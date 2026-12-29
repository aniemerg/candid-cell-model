"""R-HSA-975608. LRAT esterifies retinol presented on RBP2 (CRBP II).

PMID 1322170 (Herr and Ong 1992, liver and intestinal LRAT
preparations; the abstract does not name the species): LRAT takes
retinol directly from its carrier. For intestinal LRAT the Km is
0.32 micromolar for retinol on CRBP(II), 0.44 for free retinol and
0.78 for retinol on CRBP. Apo-CRBP is a potent competitive
inhibitor with KI 0.21 micromolar, while apo-CRBP(II) is a poor
competitor. PMID 8228637 (Herr 1993): CRBP(II), retinal reductase
and LRAT share one gradient along the small intestine. PMID 9920938
(Ruiz 1999): cells given human LRAT make all-trans retinyl ester.

l11_rbp1 has the RBP1 route, where excess apo carrier inhibits
LRAT. Add the enterocyte carrier. Apo-RBP2 binds free all-trans
retinol of l11_rbp1. LRAT takes retinol from the loaded carrier
with one ER phosphatidylcholine and yields retinyl ester, a 2-acyl
lysophosphatidylcholine and the apo carrier. Apo-RBP2 does not
inhibit, which is the measured difference between the two routes.

The limiting inputs are active LRAT, ER phosphatidylcholine and
loaded RBP2. RBP1 and RBP2 compete for the same free retinol and
the same LRAT substrate pool, and PITPNA draws the same
phosphatidylcholine. The product joins the retinyl ester that
chylomicron export in l11_cm_retinyl carries out of an intestinal
cell and that RPE65 uses elsewhere.

RBP2 is an optional enterocyte cohort, zero by default. Zero is a
default, not a measurement. Retinal bound to RBP2 and its
reduction are not included.

Compare retinyl ester and chylomicron ester export at equal
retinol and LRAT across RBP1 and RBP2 amounts. Count retinol in
free, on either carrier and in ester. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_pitpna import er_pc
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbp1 import ester, lpc, lrat, retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EnterocyteHandoff(Component):
    source = (
        "PMID 1322170. Direct carrier to enzyme delivery and the "
        "lack of apo-CRBP(II) inhibition are measured. The Km values "
        "are not mapped to U. Borrow the l11_rbp1 binding 2/(U T), "
        "release 0.5/T and bound-route transfer 1/(U U T), with no "
        "apo term. One phosphatidylcholine acyl chain per ester, as "
        "RHEA:17469. LRAT is retained."
    )
    apo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * apo * free,
                 per_cycle=[spend(1, apo), spend(1, free), form(1, bound)])
    dissociate = cycle(rate=release * bound,
                       per_cycle=[spend(1, bound), form(1, apo), form(1, free)])
    esterify = cycle(rate=handoff * enzyme * pc * bound,
                     per_cycle=[spend(1, pc), spend(1, bound), form(1, apo), form(1, lyso),
                                form(1, product)],
                     publish_extent=True)


apo = cell.stock(cytosol, "apo_rbp2", U)
bound = cell.stock(cytosol, "retinol_rbp2", U)
parts: tuple[Component, ...] = (
    EnterocyteHandoff(apo=apo, free=retinol, bound=bound, enzyme=lrat, pc=er_pc, lyso=lpc,
                      product=ester).named("l08_rbp2_lrat_handoff"),
    Access(pool=apo).named("l08_apo_rbp2_access"),
    synthesis(apo, 0 * U / T, source="Optional enterocyte RBP2 supply. Zero is a default."),
    degradation(apo, 0.1 / T, source="Assume 10 T lifetime of the apo carrier. Loaded carrier protected."),
)
start: dict[Stock, Quantity] = {apo: 0 * U, bound: 0 * U}
