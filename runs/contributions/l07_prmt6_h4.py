"""R-HSA-5205798, PMID 18079182. Add PRMT6 to the H4R3 route.

Use the same supplied H4 cohort, R3me1 intermediate and asymmetric
product as PRMT1. Either enzyme can finish the other's first transfer.
Competition with PRMT5 occurs before commitment, with no conversion
between symmetric and asymmetric products. Assume rapid binding with
identical rates at both H4 stages. The R2 peptide preference of PRMT6
is not extrapolated to R3.

Compare H4R3 pulses at fixed PRMT6 and SAM. Bound PRMT6 is withheld
from H3R2 and free H4R3me1 from PRMT5. TDRD3 can capture the released
asymmetric product. Count both complexes against total PRMT6 and H4,
and the second complex as one methyl equivalent until completion.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_h2ar11 import R11Binding, R11Transfer
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt1 import bare, mono, asymmetric
from runs.contributions.l07_prmt6 import prmt6
from runs.nuclear_inventory import cell, nucleus


class R3Capture(R11Binding):
    source = "Assume 1/(U T) capture and 2 T residence before transfer as for PRMT1 on H2A."


class R3Transfer(R11Transfer):
    source = "Assume PRMT6 completion rate 0.25/T at unit SAM after substrate binding."


first = cell.stock(nucleus, "prmt6_h4r3", U)
second = cell.stock(nucleus, "prmt6_h4r3me1", U)
parts: tuple[Component, ...] = (RemodelerAccess(pool=prmt6).named("prmt6_free_access"),)
for label, tail, held, product in (
    ("prmt6_h4_first", bare, first, mono), ("prmt6_h4_second", mono, second, asymmetric),
):
    parts += (
        R3Capture(scaffold=tail, partner=prmt6, assembled=held).named(label + "_capture"),
        RemodelerAccess(pool=held).named(label + "_access"),
        R3Transfer(complexed=held, donor=sam, spent=sah, enzyme=prmt6, marked=product).named(label + "_write"),
    )
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
