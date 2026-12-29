"""R-HSA-8849869. PMID 15537884, heterologous NMDAR expression:
PSD-95 increases opening rate with little change in mean open time
or conductance. Select two GluN1 and two GluN2A per surface channel,
one functional PSD-95 contact and the existing rapid glutamate and
glycine occupancy law. Compare calcium entry and NR2B retention with
fixed delivered channels. Count either bound form in DLG4 and receptor
totals. Leave trafficking changes out of this gating comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l03_grin1 import closed, outside, glycine, bath, calcium
from runs.contributions.l08_dlg4 import dlg4
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Dlg4Capture(SkaPairing):
    source = ("Assume exchange only in closed state, with unit encounter "
              "and 2 T residence before opening.")


class AnchoredNmdar(Component):
    source = (
        "Assume 1.5-fold opening gain over GluN1/2A reference, borrowing "
        "direction only. Retain 1 U half-response per ligand, permissive "
        "voltage, buffered ligand and unchanged calcium permeability."
    )
    shut: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    opening = parameter(3 / T, nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _both = glutamate / (glutamate + 1 * U) * glycine / (glycine + 1 * U)
    gate = flow(source=shut, target=conducting, rate=opening * shut * _both * _both)
    close = flow(source=conducting, target=shut, rate=closure * conducting)
    entry = flow(source=external, target=internal, rate=permeability * conducting * external,
                 publish_total=True)


shut = cell.stock(cytosol, "dlg4_glun12a_closed", U)
opened = cell.stock(cytosol, "dlg4_glun12a_open", U)
parts: tuple[Component, ...] = (
    Dlg4Capture(first=closed, second=dlg4, pair=shut),
    Access(pool=closed).named("glun12a_closed_access"),
    Access(pool=shut).named("dlg4_glun12a_access"),
    AnchoredNmdar(shut=shut, conducting=opened, glutamate=outside,
                  glycine=glycine, external=bath, internal=calcium),
)
start: dict[Stock, Quantity] = {shut: 0 * U, opened: 0 * U}
