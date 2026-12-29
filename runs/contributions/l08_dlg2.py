"""Q15700. J Neurosci 23:6703–6712 (2003), mouse neuronal
coimmunoprecipitation and surface assays implicate PSD-93 in NR2B
surface expression. Select one protective DLG2 contact as a
hypothesis in the human NR2B cargo pulse. No inference of direct
kinase recruitment or change in single-channel conductance.

Vary available DLG2 at fixed NR2B delivery and DLG4. Compare
endosomal NR2B and free DLG4 available to GluN2A. Include held
in surface cargo and DLG2 totals, plus free scaffold turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_dlg4 import surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DlgTwoCapture(TransContact):
    source = (
        "Assume mutually exclusive effective scaffold positions on "
        "delivered receptor cargo. Match PSD-95 capture at 1/(U T) "
        "and use 2 T residence as for GluN2A scaffold contacts."
    )


dlg2 = cell.stock(cytosol, "available_dlg2", U)
held = cell.stock(cytosol, "dlg2_retained_nr2b", U)
parts: tuple[Component, ...] = (
    DlgTwoCapture(receptor=surface, sites=dlg2, occupied=held),
    Access(pool=surface).named("unbound_nr2b_access"),
    Access(pool=dlg2).named("dlg2_access"),
    synthesis(dlg2, 0 * U / T, source="Optional postsynaptic pulse."),
    degradation(dlg2, 0.1 / T, source="Assume free residence five times contact lifetime."),
)
start: dict[Stock, Quantity] = {dlg2: 0 * U, held: 0 * U}
