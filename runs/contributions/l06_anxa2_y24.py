"""R-HSA-9865167, PTPN1 dephosphorylates annexin A2 on tyrosine 24. The
annexin pool of l12_plekhg4b is used unmodified in this cell: the
S100A10 tetramer of l08_s100a10 takes it to carry TRPV5 to the surface,
and l01_plekhg4b_pdzrhogef holds it with PIP2. Its tyrosine 24, the site
that governs that availability, was not represented. This adds the mark
and the phosphatase the event names.

Enzyme and molecular form: the ER-associated active PTPN1 of l11_ptpn1,
acting on tyrosine-phosphorylated annexin A2, and for the forward step
the adhesion CASS4:FAK:SRC assembly of l01_cass4 standing for the
Src-family activity that shear raises. What distinguishes the changed
form downstream: only unphosphorylated annexin A2 joins the S100A10
dimer in l08_s100a10 and the PIP2 scaffold of
l01_plekhg4b_pdzrhogef, so while the mark is on, TRPV5 delivery and the
PDZ-RhoGEF scaffold both lose their partner, and removing it gives them
back. One ATP per mark and one phosphate per removal.

PTPN1 is also the phosphatase for the insulin receptor in l11_ptpn1, so
this reaction competes with that reset for the same enzyme: a cell with
a tyrosine-marked annexin pool dephosphorylates its receptors more
slowly. Which kinase marks the site under disturbed flow is not settled,
so the adhesion complex here is a stand-in and is the replaceable part.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_cass4 import active as fak_src
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ptpn1 import active as ptpn1
from runs.contributions.l12_plekhg4b import annexin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinTyrosineCycle(Component):
    source = (
        "R-HSA-9865167 with PMID 32673515 as its reference, as "
        "recalled and not re-read here: PTP1B dephosphorylates "
        "annexin A2 at Tyr24 in endothelial cells under disturbed "
        "flow, and that site is the classical Src site of the "
        "protein. No rate is reported for either direction. "
        "Borrowed: the 1/(U U T) unit-pool tyrosine transfer this "
        "cell uses for adhesion kinases, as in l01_cass4, and the "
        "1/(U T) phosphatase law of l11_ptpn1 on its own substrate. "
        "Assumed: one site per annexin, the kinase and the "
        "phosphatase are both retained, a marked annexin joins "
        "neither the S100A10 dimer nor the PIP2 scaffold, which is "
        "how the consequence is represented, and the ER-associated "
        "phosphatase reaches this cytosolic substrate, as that module "
        "assumes for internalized receptors."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=removal * phosphatase * marked,
                  per_cycle=[move(1, marked, plain), form(1, pi)], publish_extent=True)


# Owned here: the tyrosine-marked annexin. The annexin pool keeps its
# owner (l12_plekhg4b) with the one policy on it in l01_s100a11, the
# kinase keeps l01_cass4, the phosphatase keeps l11_ptpn1, and the
# nucleotides and phosphate keep l10_exchange and l10_nak.
marked = cell.stock(cytosol, "anxa2_py24", U)
parts: tuple[Component, ...] = (
    AnnexinTyrosineCycle(kinase=fak_src, phosphatase=ptpn1, plain=annexin, marked=marked,
                         atp=atp_c, adp=adp_c, pi=phosphate_c).named("l06_anxa2_y24_cycle"),
    Access(pool=marked).named("l06_anxa2_py24_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
