"""Q5T2T1. PMID 17237226 supports DLG1 association with
MPP7:LIN7C as with MPP7:LIN7A. Keep B in the existing dimer
route. Assume matched L27 sites and one subunit of each type.
Vary LIN7C at fixed MPP7 and DLG1 and compare free LIN7A for
Kir2.3 retention. Count MPP7 and C in both states, DLG1 only
in junction. No extra source of scaffold or DLG1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l11_mpp7 import MppContact, mpp, dlg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinSevenCContact(MppContact):
    source = (
        "Extend LIN7A encounter rate 1/(U T) and 2 T dwell to C "
        "at both steps. Assume rapid junctional delivery on binding DLG1."
    )


lin = cell.stock(cytosol, "available_lin7c", U)
pair = cell.stock(cytosol, "mpp7_lin7c", U)
junction = cell.stock(cytosol, "junction_dlg1_mpp7_lin7c", U)
parts: tuple[Component, ...] = (
    LinSevenCContact(inhibitor=mpp, partner=lin, bound=pair).named("mpp7_bind_lin7c"),
    LinSevenCContact(inhibitor=pair, partner=dlg, bound=junction).named("mpp7_c_junction"),
    Access(pool=pair).named("mpp7_lin7c_access"),
)
# Match the short closed LIN7A and LIN7B supplies.
start: dict[Stock, Quantity] = {s: 0 * U for s in (lin, pair, junction)}
