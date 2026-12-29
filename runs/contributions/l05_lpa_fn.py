"""P08519 PMID 2531657 purified human Lp(a) binds the C-terminal
heparin-binding region of fibronectin. Use an external pulse of
intact particles, one accessible apo(a) per particle. Assume the
single mobile FN1 contact used by SDC1 excludes simultaneous occupancy.
Borrow SDC1-FN1 1/(U T) encounter and 2 T residence. Compare free SDC1
and incorporation by TGM2. Binding only, no proteolytic activity inferred.
Each bound state counts once toward mobile FN and once toward particles."""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApoAFibronectin(MatrixContact):
    source = __doc__


particle = cell.stock(cytosol, "outside_lipoprotein_a", U)
held = cell.stock(cytosol, "mobile_fn1_lipoprotein_a", U)
parts: tuple[Component, ...] = (
    ApoAFibronectin(receptor=free, matrix=particle, bound=held),
)
start: dict[Stock, Quantity] = {particle: 0 * U, held: 0 * U}
