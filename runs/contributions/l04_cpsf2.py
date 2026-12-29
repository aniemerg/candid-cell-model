"""PMID 32029631, human U7 structure, and PMID 19450530, fly core
biochemistry. Assume a stable 1:1 CPSF73:CPSF100 pair with permissive
symplekin for shared U7 and polyadenylation use. Supply zinc-loaded
CPSF73. CPSF100 is structural. This replaces direct core synthesis.
Track each subunit in free core, complete CPSF and RNA-bound forms.
Vary CPSF100 delivery at fixed histone and FOS inputs and follow
competition as pre-existing free core retires.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_cpsf6 import Access, enzyme
from runs.contributions.l04_zc3h13 import WriterCompletion
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CleavageCore(WriterCompletion):
    source = (
        "Borrow stable nuclear assembly at 0.5/(U T). Initial 0.5 U "
        "CPSF73 and 0.4 U CPSF100 reproduce prior input of 0.1 U/T."
    )


cpsf73 = cell.stock(nucleus, "zn_cpsf73", U)
cpsf100 = cell.stock(nucleus, "free_cpsf100", U)
parts: tuple[Component, ...] = (
    CleavageCore(factor=cpsf100, scaffold=cpsf73, active=enzyme),
    Access(pool=cpsf73).named("free_cpsf73_access"),
    Access(pool=cpsf100).named("free_cpsf100_access"),
    synthesis(cpsf73, 0.15 * U / T, source="Balance nuclear assembly and free loss."),
    synthesis(cpsf100, 0.14 * U / T, source="Balance nuclear assembly and free loss."),
    degradation(cpsf73, 0.1 / T, source="Borrow assembled 10 T lifetime."),
    degradation(cpsf100, 0.1 / T, source="Borrow assembled 10 T lifetime."),
)
start: dict[Stock, Quantity] = {cpsf73: 0.5 * U, cpsf100: 0.4 * U}
