"""R-HSA-174057. PMID 15029244 supports active APC/C-associated
Cdh1 turnover in mammalian G1/G0. Supply the annotated phosphorylated
nuclear complex separately from the dephosphorylated switch, assuming
permissive phosphorylation. No new kinase assignment. Count one APC/C
and FZR1 per stage, index in Ub. Released and proteasome-bound FZR1
each carry three Ub. Phosphate marks follow their parent equivalents.
Compare Aurora A donor availability and CDC20 capture by recycled APC.
Hepatocyte subunit counts cannot set nuclear active complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_cdc27 import ready
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fzr1 import AuroraTransfer, charged_c, charged_s, ube2c, ube2s
from runs.contributions.l09_rnf181 import TriUbDisposal
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_uba6 import ubiquitin
from runs.nuclear_inventory import cell, nucleus


class AutoTransfer(AuroraTransfer):
    source = (
        "Resolve three Ub per Reactome with UBE2C then UBE2S twice "
        "as for RB1-SKP2. Assume rapid E2 access, 1/(U T) transfer, "
        "no intervening separation and one self-target per complex."
    )


class AutoRelease(Component):
    source = (
        "Assume 1 T separation after tagging with rapid return of "
        "phosphorylated core to the shared CDC20-accessible pool. "
        "Transport work implicit."
    )
    completed: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    detach = cycle(rate=off * completed, per_cycle=[move(1, completed, tagged), form(1, core)],
                   publish_extent=True)


stages = tuple(cell.stock(nucleus, f"apc_phospho_fzr1_ub{i}", U) for i in range(4))
tagged, busy, retired = tuple(cell.stock(nucleus, name, U) for name in (
    "triub_phospho_fzr1", "proteasome_triub_fzr1", "retired_phospho_fzr1",
))
parts: tuple[Component, ...] = (
    *(AutoTransfer(current=stages[i], product=stages[i + 1], charged=charged_s if i else charged_c,
                   idle=ube2s if i else ube2c).named(f"fzr1_auto_{i + 1}") for i in range(3)),
    AutoRelease(completed=stages[3], tagged=tagged, core=ready),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_triub_fzr1"),
    TriUbDisposal(occupied=busy, free=nuclear_slots, ub=ubiquitin, peptides=retired)
    .named("process_triub_fzr1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, tagged, busy, retired)}
