"""Q96PX1. PMID 28655764 reports phospho-dependent CDH1 binding
and RNF157 turnover at mitotic exit in cultured human cells. Model
RNF157 as APC substrate in this window. Its neuronal FE65 ligase
role is outside the cycling cohort. Compare cyclin B commitment at
fixed charged UBE2C/S input. Do not duplicate either E2 allocation.

Q9P2P5, PMID 24163370. Human cell studies show APC/C-CDH1
degradation of NEDL2 (HECW2) as cells exit mitosis into G1.
The reported decline within four hours supports the same window,
without equating hours to T. Use the eligible cytosolic fraction
and leave its own HECT targets unspecified.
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
hecw2 = tuple(cell.stock(cytosol, f"hecw2_ub_{i}", U) for i in range(5))
busy = cell.stock(cytosol, "proteasome_rnf157", U)
products = cell.stock(cytosol, "rnf157_peptide_equivalents", U)
held = cell.stock(cytosol, "proteasome_hecw2", U)
retired = cell.stock(cytosol, "hecw2_peptide_equivalents", U)


def exit_route(name, chain, occupied, peptides):
    return (
        *(ExitTransfer(apc=late.active, current=chain[i], product=chain[i + 1],
                       charged=late.charged_c if i == 0 else late.charged_s,
                       idle=late.ube2c if i == 0 else late.ube2s).named(f"{name}_transfer_{i}")
          for i in range(4)),
        Delivery(extracted=chain[-1], available=free, occupied=occupied).named(f"deliver_{name}"),
        Process(bound=occupied, free=free, products=peptides).named(f"process_{name}"),
    )


parts: tuple[Component, ...] = (
    *exit_route("rnf157", stages, busy, products),
    *exit_route("hecw2", hecw2, held, retired),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (*stages, busy, products, *hecw2, held, retired)
}
