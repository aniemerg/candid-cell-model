"""PMID 22777741 reports direct TBCB:p150 interaction and reduced
microtubule localization of p150 at high TBCB, with little change
in network morphology. Test reversible sequestration of the free
p150 fraction before shoulder incorporation as one explanation.
No claim of masking either p150 in mature dynactin.

At fixed new DCTN1 input and no preassembled dynactin compare
BICD2 cargo movement and alpha-tubulin handoff across TBCB pulses.
Resolve one free chain per cofactor. Each completed dynactin still
counts two p150 and each half shoulder one. Do not infer an axonal
transport phenotype from the binding study.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tbcb import tbcb
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dctn2 import p150
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CofactorPartition(BAF45Binding):
    source = (
        "Assume mutually exclusive tubulin and p150 occupancy and "
        "cytosolic residence 2 T after unit encounter 1/(U T)."
    )


bound = cell.stock(cytosol, "tbcb_free_dctn1_contact", U)
parts: tuple[Component, ...] = (
    Access(pool=p150).named("free_dctn1_access"),
    CofactorPartition(scaffold=tbcb, partner=p150, assembled=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
