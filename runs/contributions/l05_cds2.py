"""R-HSA-1483165. The branch point: ER phosphatidate either loses its
phosphate to lipin or takes a cytidine, and only one of those is in
this cell.

l05_impa1 spends ER CDP-DAG with CDIPT to make phosphatidylinositol
and says it assumes "a finite ER CDP-DAG pulse", so that pool starts
at 1 U and nothing refills it. On the other side, the ER
phosphatidate of l10_ctdnep1 is made by the AGPAT routes
(l11_agpat4, l10_palmitoyl_lpa, l10_stearoyl_lpa, l10_agpat4_dha,
l10_delta4) and has one fate, the CTDNEP1-activated lipin 1
phosphatase that takes it to diacylglycerol. This file adds the
other fate.

CDS2 (O95674) transfers a cytidylyl group from CTP to phosphatidate,
giving CDP-diacylglycerol and pyrophosphate. The event's references
are PMID 3718705, 9407135 and 8380172. The mitochondrial branch of
the same chemistry is separate: l01_serac1 holds its own matrix
CDP-DAG, which TAMM41 territory feeds and which CRLS1 and PGS1
spend, and l05_impa1 says plainly to keep the two apart. This
reaction is the ER one and touches only the ER pool.

What limits the step: ER phosphatidate, now contested between this
cytidylylation and the lipin 1 route, and cytosolic CTP, which the
ethanolamine-phosphate cytidylyltransferase of l12_sgpl1 and the
tRNA nucleotidyltransferase of l03_trnt1 also draw on. So a cell
making CDP-DAG competes for CTP with CDP-ethanolamine synthesis and
with CCA addition on tRNA, and takes phosphatidate away from
diacylglycerol.

What the product changes next: CDP-DAG is the donor CDIPT needs, so
phosphatidylinositol synthesis in l05_impa1 stops depending on a
seeded pulse and starts depending on phosphatidate supply and CTP.
Downstream of that, PI is what PITPNA moves and what the kinases
turn into PI4P, PIP2 and PIP3, so the lipid-signalling arms of this
cell now trace back to this branch. The pyrophosphate joins the pool
that the aminoacyl-tRNA and DTD1 routes share.

Absorbed or unresolved: CDS1, the paralogue, is not resolved, so the
one enzyme stock stands for both ER activities and no isoform
preference is implied. Phosphatidate is one generic ER species here,
as l10_ctdnep1 keeps it, so no acyl-chain selectivity is expressed,
although CDS enzymes are reported to prefer particular species. The
magnesium requirement, the membrane topology and any channelling to
CDIPT are absorbed into the rate. No measured Km or kcat for the
human enzyme is used; the rate is the cell's standard two-substrate
unit-input scale, the same form and constant as the cytidylyl
transfer of l12_sgpl1. The supply is on by default at the same
balance as that enzyme, so the ER pool refills rather than draining,
which is the change: set the supply to zero to recover the earlier
pulse-only behaviour. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l05_impa1 import donor as cdp_dag
from runs.contributions.l10_ctdnep1 import pa
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PaCytidylylation(Component):
    source = (
        "Reactome R-HSA-1483165 with O95674 and the event's references "
        "PMID 3718705, 9407135 and 8380172. One CTP per phosphatidate, "
        "one pyrophosphate released, the enzyme retained. Borrow the "
        "cytidylyl transfer form and the 1/(U² T) unit-input constant "
        "of the ethanolamine-phosphate cytidylyltransferase in "
        "l12_sgpl1, linear in both substrates in the dilute regime. "
        "Magnesium and protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activation * enzyme * lipid * ctp,
        per_cycle=[move(1, lipid, product), spend(1, ctp), form(1, ppi)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "er_cds2", U)
parts: tuple[Component, ...] = (
    PaCytidylylation(enzyme=enzyme, lipid=pa, ctp=ctp, product=cdp_dag,
                     ppi=ppi).named("l05_cds2_pa_cytidylylation"),
    # Phosphatidate keeps the shared draw of l10_ctdnep1, CTP the share
    # of l03_trnt1, and CDP-DAG and pyrophosphate their owners. Only the
    # enzyme is declared here.
    synthesis(enzyme, 0.05 * U / T, source=(
        "Assume balanced delivery at 1 U active enzyme, as for the "
        "transferase of l12_sgpl1. No Translation makes it."
    )),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T lifetime used for that transferase."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
