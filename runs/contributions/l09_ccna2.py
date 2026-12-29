"""R-HSA-174171. PMID 31455778 shows cyclin A2 recognition by
checkpoint-bound APC in reconstitution. Also include free APC-CDC20
after checkpoint satisfaction. Assume accessible Cks on the carried-over cyclin A2-CDK1.
MCC remains intact through release, competing with ANAPC15 turnover.
Include each intermediate in CDK1 and cyclin totals, and each MCC stage
in MCC and APC totals (two CDC20). Late stages contain one CDC20. No interphase MCC input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_fmnl2 import enzyme, cdk
from runs.contributions.l08_mad2l1 import held
from runs.contributions import l09_fzr1 as apc
from runs.contributions.l09_ccnb1 import CyclinDocking, CyclinRelease, paired
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CheckpointCyclin(apc.AuroraRecognition):
    source = "Borrow APC capture 1/(U T), 0.5/T escape and 1/T release. Pool alternative docking modes."


class CyclinAChain(apc.AuroraTransfer):
    source = "Assume four Ub, UBE2C initiation and UBE2S extension at 1/(U T) as for cyclin B."


class RecoverCdk(Component):
    source = "Assume 1 T CDK1 dissociation before capture as for cyclin B."
    complexed: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    off = parameter(1 / T, nonnegative=True)
    release = cycle(rate=off * complexed, per_cycle=[move(1, complexed, tagged), form(1, kinase)])


stages = tuple(cell.stock(cytosol, f"mcc_apc_cdk1_ccna2_ub{i}", U) for i in range(5))
released, tagged, busy, products = (cell.stock(cytosol, key, U) for key in (
    "cdk1_tagged_ccna2", "tagged_ccna2", "proteasome_ccna2", "ccna2_peptide_equivalents"))
# R-HSA-174104, PMID 31455778. Lump two post-checkpoint binding
# modes, borrowing the opposed-pair gate and release of cyclin B.
# Each chain retains APC and CDK1 through the fourth transfer.
late = tuple(cell.stock(cytosol, f"cdc20_cdk1_ccna2_ub{i}", U) for i in range(5))
parts: tuple[Component, ...] = (
    CyclinDocking(ligase=apc.early, opposed=paired, kinase=enzyme, bound=late[0]).named("dock_late_ccna2"),
    Access(pool=late[0]).named("cdc20_ccna2_access"),
    *(CyclinAChain(current=late[i], product=late[i+1],
                   charged=apc.charged_s if i else apc.charged_c, idle=apc.ube2s if i else apc.ube2c)
      .named(f"cdc20_ccna2_add_{i+1}") for i in range(4)),
    CyclinRelease(ligase=apc.early, held=late[-1], cdk=cdk, cyclin=tagged).named("release_late_ccna2"),
    Access(pool=held).named("mcc_apc_cdc20_access"),
    Access(pool=enzyme).named("ccna2_cdk1_access"),
    Access(pool=stages[0]).named("mcc_ccna2_access"),
    CheckpointCyclin(ligase=held, client=enzyme, bound=stages[0], completed=stages[-1], tagged=released),
    *(CyclinAChain(current=stages[i], product=stages[i+1],
                   charged=apc.charged_s if i else apc.charged_c, idle=apc.ube2s if i else apc.ube2c)
      .named(f"apc_ccna2_add_{i+1}") for i in range(4)),
    RecoverCdk(complexed=released, kinase=cdk, tagged=tagged),
    # USP37 in l09_usp37 strips the chain off the tagged cyclin beside the
    # proteasome delivery below, so the pool needs one shared policy.
    Access(pool=tagged).named("tagged_ccna2_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_ccna2"),
    Process(bound=busy, free=free, products=products).named("process_ccna2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, *late, released, tagged, busy, products)}
