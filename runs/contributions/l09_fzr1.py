"""Mitotic exit pulse with dephosphorylated FZR1 supplied explicitly.

Q9UM11 is FZR1/CDH1 (FRZ1 spelling in CPX-6088). Preserve the inferred
(0) multiplicities by counting functional coactivator sets. Primary human
cells with reduced CDH1 accumulated cyclin B and Aurora A (doi:10.1038/
sj.onc.1210703). Follow the late accessible pools only. Earlier cyclin B
loss through CDC20 precedes this pulse and is not inferred from FZR1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_fbxl7 as aurora, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_securin import active as early
from runs.contributions.l09_spop import Tagging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoactivatorSwitch(Component):
    source = (
        "CPX-6088 Description. At low CDK activity lump dissociation and "
        "rebinding into one irreversible exchange. Assume 1 T switching "
        "at 1 U competent FZR1. Count displaced CDC20 before disposal."
    )
    early: Stock = reads_amount(U)
    fzr1: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    switch = cycle(
        rate=binding * early * fzr1,
        per_cycle=[spend(1, early), spend(1, fzr1), form(1, late), form(1, displaced)],
        publish_extent=True,
    )


fzr1 = cell.stock(cytosol, "competent_fzr1", U)
active = cell.stock(cytosol, "active_apc_fzr1", U)
cdc20 = cell.stock(cytosol, "displaced_cdc20", U)
cyclin = cell.stock(cytosol, "late_cyclin_b", U)
tagged = cell.stock(cytosol, "tagged_cyclin_b", U)
occupied = cell.stock(cytosol, "proteasome_cyclin_b", U)
products = cell.stock(cytosol, "cyclin_b_peptide_equivalents", U)
exchange = CoactivatorSwitch(early=early, fzr1=fzr1, late=active, displaced=cdc20)
# Borrow the same synthetic commitment and processing scales as FBXL7.
tag_b = Tagging(ligase=active, donor=donor, client=cyclin, tagged=tagged).named("tag_cyclin_b")
tag_a = Tagging(ligase=active, donor=donor, client=aurora.client,
                tagged=aurora.tagged).named("apc_tag_aurka")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_cyclin_b")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_cyclin_b")
parts: tuple[Component, ...] = (
    exchange, tag_b, tag_a, delivery, processing,
    p.Access(pool=early).named("apc_cdc20_access"),
    p.Access(pool=aurora.client).named("aurka_tagging_access"),
    synthesis(fzr1, 0 * U / T, source="Optional preactivated FZR1 cohort with no further input."),
    degradation(active, 0.1 / T, source="Assume same assembled lifetime as APC–CDC20."),
    degradation(cdc20, 1 / T, source="Assume rapid displaced coactivator loss over 1 T."),
)
# Add an FZR1 pulse to engage the exchange. The initial residual cyclin is synthetic.
start: dict[Stock, Quantity] = {
    fzr1: 0 * U, active: 0 * U, cdc20: 0 * U, cyclin: 0.5 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
