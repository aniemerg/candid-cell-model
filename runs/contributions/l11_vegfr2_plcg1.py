"""Phosphorylated VEGFR2 marks PLCG1 and releases it to the membrane lipid pool.

At fixed surface phospho-VEGFR2 vary free PLCG1, or add CADM4 or pit
access, and compare released phospho-PLCG1, PIP2 cleavage and ITPKB
flux. The receptor site is returned when the marked enzyme leaves and
can dock another PLCG1, meet CADM4 or enter a pit. Count PLCG1 across
free, docked, receptor-held and released stocks, with one ATP phosphate
per marked enzyme. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import marked as receptor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_flt1 import free, product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Vegfr2PlcRelay(Component):
    source = (
        "R-HSA-4420202 with its preceding R-HSA-4420121 docking and "
        "R-HSA-4420153 phosphorylation. P35968 and P19174. "
        "PMID 11387210 KDR Tyr1175 is the single autophosphorylation "
        "site required for VEGF-dependent PLC-gamma binding and "
        "activation in endothelial cells. PMID 11600407 event "
        "reference. Treat the tracked l05_cadm4 phosphosite as Tyr1175, "
        "one PLCG1 per receptor unit. Borrow the FLT1 values: 1/(U T) "
        "docking, 1/T escape, 1/(U T) transfer at unit ATP. Resolve "
        "release of the marked enzyme as its own step, assumed 1/T, "
        "after which it joins the membrane-accessible pool that "
        "l12_itpkb reads for PIP2 cleavage. Receptor phosphate is kept. "
        "Docked and held receptor is assumed protected from CADM4 and "
        "pit entry. PLCG1 supply, loss and sharing stay in l12_flt1. "
        "No PLCG1 phosphatase, as in the FLT1 route."
    )
    receptor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * free,
                 per_cycle=[move(1, receptor, docked), spend(1, free)])
    escape = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, receptor), form(1, free)])
    phosphorylate = cycle(rate=transfer * docked * atp,
                          per_cycle=[move(1, docked, held), move(1, atp, adp)], publish_extent=True)
    depart = cycle(rate=departure * held,
                   per_cycle=[move(1, held, receptor), form(1, product)], publish_extent=True)


docked, held = (cell.stock(cytosol, name, U) for name in (
    "vegfr2_py1175_plcg1", "vegfr2_py1175_phospho_plcg1"))
parts: tuple[Component, ...] = (
    Vegfr2PlcRelay(receptor=receptor, free=free, docked=docked, held=held, product=product,
                   atp=atp_c, adp=adp_c).named("l11b_vegfr2_plcg1_relay"),
)
start: dict[Stock, Quantity] = {docked: 0 * U, held: 0 * U}
