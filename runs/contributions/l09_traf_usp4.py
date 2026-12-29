"""R-HSA-8869456. PMID 22029577 reports USP4 association and
deubiquitination of TRAF2/6 in cultured cells. Supply tagged adaptor
pulses distinct from proteasome-directed ZFAND6 clients. Assume
rapid nucleocytoplasmic exchange of free USP4. While occupied it
cannot edit SART3 clients. Count one detached chain package per edit.
Only released TRAF2 enters the available MLST8 ligase pool, an
accessibility hypothesis. No downstream TRAF6 signaling inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_usp4 import enzyme
from runs.contributions.l09_traf2 import traf2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Hydrolysis
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrafCapture(InhibitorBinding):
    source = "One client per mobile enzyme. Assume unit encounter at 1 U and 2 T residence."


class TrafEditing(Usp21Hydrolysis):
    source = "Borrow PRP3 unit 1 T cleavage scale per bound package with water buffered."


two, six, held2, held6, traf6, released = states = tuple(cell.stock(cytosol, key, U) for key in (
    "ub_adaptor_traf2", "ub_adaptor_traf6", "usp4_traf2", "usp4_traf6", "edited_traf6", "usp4_traf_packages"))
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("mobile_usp4_access"),
    *(part for label, substrate, held, client in (
        ("traf2", two, held2, traf2), ("traf6", six, held6, traf6),
    ) for part in (
        Access(pool=held).named("usp4_held_" + label),
        TrafCapture(inhibitor=enzyme, partner=substrate, bound=held).named("usp4_bind_" + label),
        TrafEditing(occupied=held, enzyme=enzyme, site=client, returned=released).named("usp4_edit_" + label),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
