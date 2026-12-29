"""R-HSA-2395512 P22570-1, PMIDs 22101253 and 20547883.
Select the short active human adrenodoxin reductase isoform.
Require FAD after matrix entry and count one bound flavin per
additional active chain. Retain l06_fdxr reduction of two FDX2
per NADPH and the FDX1 clients using rapid exchange.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr
from runs.contributions.l03_etfdh import EtfdhFad
from runs.contributions.l03_slc25a32 import inside
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l06_fdxr import fdxr
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class ReductaseActivation(EtfdhFad):
    source = (
        "Assume one T encounter at unit FAD as for ETFDH. "
        "Keep flavin bound through FDXR redox cycles and "
        "retire it with the existing active protein loss."
    )


message, inactive, engaged, precursor = (
    cell.stock(cytosol, "short_fdxr_" + state, U)
    for state in ("mrna", "inactive", "ribosomes", "precursor")
)
apo = cell.stock(matrix, "apo_fdxr", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("fdxr", precursor, apo)
parts += (
    tr.MessageDecay(message=message, inactive=inactive).named("fdxr_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=precursor).named("translate_fdxr"),
    ReductaseActivation(precursor=apo, flavin=inside, bound=fdxr),
)
# Replace background mature supply with short message. Vary
# matrix FAD and compare ACO2 maturation with ETFDH loading.
# Count every processed chain once as apo or via activation extent.
start.update({s: 0 * U for s in (message, inactive, engaged, precursor, apo)})
