"""Reactome R-HSA-8959573 and PMID 24671035. Track only the
enhanced LC3 engagement route for outer-membrane FUNDC1 with
Ser17 phosphorylated by ULK1 and inhibitory sites permissive.
The incoming stock is a cytosol-facing receptor-bearing patch.
Upstream kinase owns phosphate transfer. Neither total basal
mitophagy nor complete matrix breakdown is inferred.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


ps17 = cell.stock(cytosol, "mito_fundc1_ps17", U)
closed = cell.stock(cytosol, "closed_fundc1_mito_carrier", U)
delivered = cell.stock(cytosol, "lysosome_delivered_fundc1_mito_patch", U)
# Borrow one LC3-PE equivalent per normalized patch and 1 U/T
# unit-input closure from ph.Expansion. Collapse lipidation, LIR
# engagement and closure. Do not debit soluble LC3 again for binding.
expansion = ph.Expansion(catalyst=ph.active, cargo=ps17, charged=ph.charged,
                         lipid=ph.lipid, closed=closed).named("fundc1_mito_expansion")
fusion = ph.AutophagicDelivery(
    closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
    available=lys.ready, spent=lys.spent,
).named("fundc1_mito_delivery")
parts: tuple[Component, ...] = (expansion, fusion)
# At fixed ER cargo compare absent versus unit marked input. Each
# closure competes with RTN3L for charged LC3. Count pS17 + closed +
# delivered for this pulse, with delivered including receptor cargo.
start: dict[Stock, Quantity] = {ps17: 0 * U, closed: 0 * U, delivered: 0 * U}
