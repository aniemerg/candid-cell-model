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
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_uba1 import loaded, enzyme as uba1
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
# PMID 19822757, human APC/C K11 chain formation. Restrict to
# the cyclin B cohort. UBE2C initiates and UBE2S elongates. Represent
# commitment by four Ub as in l09_per2, without claiming a threshold.
class CyclinTransfer(Component):
    source = (
        "Assume distributive APC/C encounters. Borrow 1/(U² T) "
        "transfer from the earlier donor-package approximation per "
        "single Ub. Retain APC/C and discharge the cognate E2."
    )
    apc: Stock = reads_amount(U)
    current: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    add = cycle(rate=transfer * apc * current * charged,
                per_cycle=[spend(1, current), spend(1, charged), form(1, product), form(1, idle)])


ube2c = cell.stock(cytosol, "free_ube2c", U)
ube2s = cell.stock(cytosol, "free_ube2s", U)
charged_c = cell.stock(cytosol, "ube2c_ub", U)
charged_s = cell.stock(cytosol, "ube2s_ub", U)
chain = tuple(cell.stock(cytosol, f"late_cyclin_b_ub_{i}", U) for i in range(1, 4))
stages = (cyclin, *chain, tagged)
tag_b = tuple(
    CyclinTransfer(apc=active, current=stages[i], product=stages[i + 1],
                   charged=charged_c if i == 0 else charged_s,
                   idle=ube2c if i == 0 else ube2s).named(f"cyclin_b_transfer_{i+1}")
    for i in range(4)
)
tag_a = Tagging(ligase=active, donor=donor, client=aurora.client,
                tagged=aurora.tagged).named("apc_tag_aurka")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_cyclin_b")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_cyclin_b")
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=ube2c, released=uba1, loaded=charged_c).named("charge_ube2c"),
    E2Exchange(donor=loaded, acceptor=ube2s, released=uba1, loaded=charged_s).named("charge_ube2s"),
    p.Access(pool=ube2c).named("ube2c_access"),
    p.Access(pool=ube2s).named("ube2s_access"),
    p.Access(pool=charged_s).named("charged_ube2s_access"),
    *(synthesis(s, 0 * U / T, source="Single mitotic pulse of E2 partners.")
      for s in (ube2c, ube2s)),
    *(degradation(s, 0.1 / T, source="Borrow UBE2R2 idle lifetime of 10 T.")
      for s in (ube2c, ube2s)),
    exchange, *tag_b, tag_a, delivery, processing,
    p.Access(pool=early).named("apc_cdc20_access"),
    p.Access(pool=aurora.client).named("aurka_tagging_access"),
    synthesis(fzr1, 0 * U / T, source="Optional preactivated FZR1 cohort with no further input."),
    degradation(active, 0.1 / T, source="Assume same assembled lifetime as APC–CDC20."),
    degradation(cdc20, 1 / T, source="Assume rapid displaced coactivator loss over 1 T."),
)
# Add an FZR1 pulse to engage the exchange. The initial residual cyclin is synthetic.
start: dict[Stock, Quantity] = {
    # Match UBE2R2 pulse size. Supply free ubiquitin with active FZR1.
    ube2c: 0.25 * U, ube2s: 0.25 * U, charged_c: 0 * U, charged_s: 0 * U,
    **{s: 0 * U for s in chain},
    fzr1: 0 * U, active: 0 * U, cdc20: 0 * U, cyclin: 0.5 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
