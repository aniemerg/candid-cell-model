"""Supply the same Golgi TNAP metalation sites from ZnT7 homodimers.

Compare two free subunits against one inserted dimer with ZnT5/6
absent. Include both subunits per assembled unit and two zinc ions per
mature TNAP site. The metalation step remains in l11_znt5.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_zinc import ZincAntiport, mobile
from runs.contributions.l09_tmem165 import protons
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l11_znt4 import ZincDimerization
from runs.contributions.l11_znt5 import lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ZnT7Pair(ZincDimerization):
    source = (
        "Q8NEW0 doi:10.1038/s41467-023-40521-5 human Golgi ZnT7 "
        "dimer structures. Borrow ZnT4 irreversible pairing at "
        "0.25/(U T) and 2/T access shared with free subunit loss."
    )


class ZnT7Loading(ZincAntiport):
    source = (
        "PMID 15994300 secretory Zn delivery and alkaline phosphatase. "
        "RHEA:29351 specifies zinc alone. Assume ZnT5/6-like two lumen "
        "protons exchanged per imported Zn and sufficient gradient for "
        "forward flux. Borrow ZnT4 1/T zinc depletion at 1 U dimers "
        "and 2 U acid, pooling both protomer activities."
    )


subunits = cell.stock(cytosol, "golgi_znt7_subunits", U)
active = cell.stock(cytosol, "golgi_znt7_homodimers", U)
parts: tuple[Component, ...] = (
    ZnT7Pair(subunits=subunits, active=active),
    ZnT7Loading(carrier=active, mobile=mobile, stored=lumen, acid=protons, displaced=h_in),
    synthesis(subunits, 0 * U / T, source="Optional ZnT7 subunit pulse."),
    degradation(subunits, 0.1 / T, source="Assume 10 T mean free lifetime and stable assembled dimer."),
)
start: dict[Stock, Quantity] = {subunits: 0 * U, active: 0 * U}
