"""R-HSA-9824892, PMID 27247382. Follow K63-polyubiquitinated
mitochondrial patches bearing pS172-TBK1 and pS177-OPTN. Treat both
as retained through capture. A short pulse tracks the enhanced
Ser177 route only, without excluding basal binding or parallel receptors.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class OptineurinCapture(Component):
    source = (
        "Assume shared ATG3-bound LC3 equivalents represent LC3B. "
        "Use the phagophore unit-input lipidation rate with a finite "
        "recipient membrane patch. Count one LC3B-PE docking equivalent "
        "per receptor patch. Assume rapid closure upon engagement at "
        "1/T with unit local LC3B-PE. Track only the accessible marker."
    )
    catalyst: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    docking: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    conjugation = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    lipidate = cycle(
        rate=conjugation * catalyst * charged * lipid * membrane,
        per_cycle=[spend(1, charged), spend(1, lipid), spend(1, membrane), form(1, docking)],
    )
    bind = cycle(rate=capture * docking * target,
                 per_cycle=[spend(1, docking), spend(1, target), form(1, closed)],
                 publish_extent=True)


target, membrane, docking, closed, delivered = (
    cell.stock(cytosol, name, U) for name in (
        "mito_k63ub_ps172_tbk1_ps177_optn", "optn_recipient_membrane",
        "optn_accessible_lc3b_pe", "closed_optn_mito_carrier", "lysosome_delivered_optn_patch",
    )
)
capture = OptineurinCapture(catalyst=ph.active, charged=ph.charged, lipid=ph.lipid,
                            membrane=membrane, docking=docking, target=target, closed=closed)
fusion = ph.AutophagicDelivery(
    closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
    available=lys.ready, spent=lys.spent,
).named("optn_mito_delivery")
parts: tuple[Component, ...] = (capture, fusion)
# Vary supplied membrane with fixed target and concurrent p62 cargo.
# Docking + closed adds to LC3-PE balance until fusion returns outer.
# Target + closed + delivered retains the tagged patch and both partners.
start: dict[Stock, Quantity] = {s: 0 * U for s in (target, membrane, docking, closed, delivered)}
