"""Extend VCL protection to plakoglobin-bearing CDH1.
Compare vinculin remaining for CTNNB1 contacts and paxillin as JUP
supply varies. Count each load-bearing state as one completed JUP
contact and only the protected form toward vinculin occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cdh1_actin import filament
from runs.contributions.l01_vcl import VinculinContact, free
from runs.contributions.l06_cdh1_jup_p120 import junction
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JupLoad(Component):
    source = (
        "R-HSA-9934294 JUP alternative and PMID 9700171 CTNNA1:VCL. "
        "Select ACTB and assume rapid weak-state equilibration with "
        "half of encounters reaching a load-bearing state under sustained "
        "tension. Borrow l01_cdh1_actin 0.7/(U T) encounter and 0.1/T "
        "relaxation. Sample sides without consuming actin."
    )
    contact: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    strong: Stock = reads_amount(U)
    encounter = parameter(0.35 / (U*T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    engage = flow(source=contact, target=strong, rate=encounter * contact * polymer)
    relax = flow(source=strong, target=contact, rate=off * strong)


strong = cell.stock(cytosol, "cdh1_jup_catenins_actin_strong", U)
protected = cell.stock(cytosol, "vinculin_cdh1_jup_catenins_strong", U)
parts: tuple[Component, ...] = (
    JupLoad(contact=junction, polymer=filament, strong=strong),
    VinculinContact(contact=strong, vinculin=free, protected=protected).named("jup_vinculin"),
)
start: dict[Stock, Quantity] = {strong: 0 * U, protected: 0 * U}
