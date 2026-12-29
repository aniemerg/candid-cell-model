"""Human-GEM 2.2.0 MAR12197 (CC BY 4.0), Q06520.
Compare PAP generation and UGT or BAAT output at matched DCA.
The complex sequesters one free DCA and one enzyme. Count one
PAPS lost per PAP and DCA 3-sulfate produced.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_dca24 import dca
from runs.contributions.l06_cdca import BileAcidCapture, active, pap, paps
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxycholateSulfation(BileAcidCapture):
    source = (
        "PMID 20102295 human SULT2A1 apparent intrinsic clearance "
        "of UDCA was about 1.5 times DCA and 9 times CDCA. Apply "
        "9/1.5 to the dilute CDCA capture coefficient only. Assume "
        "common 1/T release and transfer, 1 U nucleotide scales "
        "and buffered protons. No measured microscopic rates."
    )


held = cell.stock(cytosol, "sult2a1_dca", U)
sulfate = cell.stock(cytosol, "deoxycholate_3_sulfate", U)
parts: tuple[Component, ...] = (
    DeoxycholateSulfation(enzyme=active, bile=dca, complexed=held, product=sulfate,
                          donor=paps, spent=pap, capture=6 / (U * T)),
    Access(pool=held).named("sult2a1_dca_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, sulfate: 0 * U}
