"""R-HSA-5419271 PMIDs 22172991, 20186120 and 17803939.
Follow one canonical MT-CO2 stop pulse on intact unmarked message,
separate from l03_trmt61b ongoing translation. Use unmodified MTRF1L.
Interpret the black-box GTP cost through GFM2 recycling. Do not
assign hydrolysis of another GTP to the class I release factor.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_gfm2 as recycle, l03_trmt61b as mt
from runs.contributions.l03_gfm1 import release
from runs.contributions.l03_mtrf1 import NativeTermination
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Co2Termination(NativeTermination):
    source = (
        "Match native CO1 terminal pulse timing and permissive GTP "
        "dependence as assumptions. Include a departing E-site tRNA "
        "and a second P-site tRNA. Pool membrane insertion with "
        "release. Return the unmodified CO2 message on splitting."
    )


terminal, bound, post, previous, trna = (
    cell.stock(matrix, "mt_co2_" + name, U)
    for name in ("terminal", "bound", "post", "previous", "trna")
)
parts: tuple[Component, ...] = (
    Co2Termination(enzyme=release, terminal=terminal, bound=bound, post=post,
                   chain=mt.protein2, previous=previous, gtp=gtp, mrrf=recycle.mrrf,
                   loaded=recycle.loaded, held=recycle.held, small=mt.small,
                   message=mt.co2, trna=trna),
)
# At fixed terminal CO2 vary competing Arg stops. Compare COX20
# capture. Each release leaves one post particle until splitting.
start: dict[Stock, Quantity] = {s: 0 * U for s in (terminal, bound, post, previous, trna)}
