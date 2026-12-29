"""P12110, PMID 18400749 and l02_col6. A collagen VI tetramer
requires four completed alpha2 chains. Replace the free ER alpha2
pulse by an optional cytosolic message. At fixed alpha1 and alpha3,
follow competition with soluble cargo for entry and later COPII use.
Each occupied state holds one nascent chain, one 80S and one channel.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_secretory as entry
from runs.contributions.l02_col6 import two
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaTwoSixEntry(entry.LuminalTransit):
    source = (
        "Assume classical SEC61 entry for secreted COL6A2. Transfer "
        "the soluble cargo initiation scale 1/(U² T) and 1 T transit "
        "as placeholders. Include signal removal and maturation of "
        "this chain in delivery, with modification donors buffered."
    )


message = cell.stock(cytosol, "col6a2_template", U)
busy = cell.stock(cytosol, "col6a2_sec61_80s", U)
parts: tuple[Component, ...] = (
    AlphaTwoSixEntry(template=message, channel=entry.site, ribosome=entry.free,
                      complex_=busy, lumen=two),
)
start: dict[Stock, Quantity] = {message: 0 * U, busy: 0 * U}
