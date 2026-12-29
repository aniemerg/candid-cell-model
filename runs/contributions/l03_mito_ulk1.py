"""Reactome R-HSA-8948136. PMID 24671035 links recruitment to
fragmented mitochondria with FUNDC1 under hypoxia. Resolve a
cytosol-facing outer-membrane kinase, never a matrix import.
Count ULK1 equivalents with associated factors implicit and assume
immediate restoration of initiation competence upon return.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_ulk import kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoULK1(Component):
    source = (
        "Use accessible FUNDC1 on damaged patches as a proxy for "
        "recruitment opportunity. Assume transient landing rather than "
        "a persistent enzyme-substrate complex. Match recruitment to "
        "the unit-input Beclin priming hazard and allow a mean 1 T stay. "
        "Cytosolic ULK1 supply and NEDD4L loss retain their owners."
    )
    free: Stock = reads_amount(U)
    patches: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = flow(source=free, target=local, rate=capture * free * patches, publish_total=True)
    return_to_cytosol = flow(source=local, target=free, rate=release * local)


fundc1 = cell.stock(cytosol, "mito_fundc1_permissive_unmarked", U)
local = cell.stock(cytosol, "active_ulk1_mito_outer_surface", U)
traffic = MitoULK1(free=kinase, patches=fundc1, local=local)
parts: tuple[Component, ...] = (traffic,)
# Vary the finite accessible patch pulse at matched Beclin input.
# Local ULK1 is withheld from PI3KC3 recruitment and NEDD4L tagging.
# Include local in l09_nedd4l's ULK1 balance. Ser17 transfer uses
# local kinase and converts fundc1 to l03_fundc1.ps17 separately.
start: dict[Stock, Quantity] = {fundc1: 0 * U, local: 0 * U}
