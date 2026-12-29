"""Q96PX1. PMID 28655764 reports phospho-dependent CDH1 binding
and RNF157 turnover at mitotic exit in cultured human cells. Model
RNF157 as APC substrate in this window. Its neuronal FE65 ligase
role is outside the cycling cohort. Compare cyclin B commitment at
fixed charged UBE2C/S input. Do not duplicate either E2 allocation.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_fzr1 as late
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ExitTransfer(late.CyclinTransfer):
    source = (
        "Borrow cyclin B coefficients and four-transfer threshold "
        "as a provisional APC mechanism. One UBE2C initiation and "
        "three UBE2S extensions. Retain Ub and phosphate equivalents "
        "with products. Supply prephosphorylated substrate once."
    )


stages = tuple(cell.stock(cytosol, f"phospho_rnf157_ub_{i}", U) for i in range(5))
busy = cell.stock(cytosol, "proteasome_rnf157", U)
products = cell.stock(cytosol, "rnf157_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    *(ExitTransfer(apc=late.active, current=stages[i], product=stages[i + 1],
                   charged=late.charged_c if i == 0 else late.charged_s,
                   idle=late.ube2c if i == 0 else late.ube2s).named(f"rnf157_transfer_{i}")
      for i in range(4)),
    Delivery(extracted=stages[-1], available=free, occupied=busy).named("deliver_rnf157"),
    Process(bound=busy, free=free, products=products).named("process_rnf157"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, busy, products)}
