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
from runs.contributions.l09_securin import active as early
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_uba1 import loaded, enzyme as uba1, ubiquitin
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


class APC2Initiation(Component):
    source = (
        "Q9UJX6. PMC4991212 positions charged UBE2C via APC2 WHB "
        "and APC11 RING. Assume reversible docking before productive "
        "cyclin engagement. Borrow extension 1 T unit-input binding "
        "and transfer and 2 T residence. The occupied enzyme withholds "
        "one APC/C-FZR1 and one UBE2C-Ub from parallel reactions. "
        "Total hepatocyte APC2 (PMID 35579278) does not set occupancy."
    )
    apc: Stock = reads_amount(U)
    current: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=association * apc * charged,
                 per_cycle=[spend(1, apc), spend(1, charged), form(1, docked)])
    release = cycle(rate=off * docked,
                    per_cycle=[spend(1, docked), form(1, apc), form(1, charged)])
    # Q9UM13. doi:10.1038/nature09625 budding yeast Cdh1/APC10
    # D-box recognition extrapolated to the human late cyclin B pool.
    # Assume ordered capture after E2 positioning, with a 2 T escape
    # time. Count recognized also in cyclin, UBE2C, Ub and APC totals.
    # Compare free cyclin for UBE3D as recognition varies.
    recognition = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=recognition * docked * current,
                    per_cycle=[spend(1, docked), spend(1, current), form(1, recognized)])
    disengage = cycle(rate=escape * recognized,
                      per_cycle=[spend(1, recognized), form(1, docked), form(1, current)])
    add = cycle(rate=transfer * recognized,
                per_cycle=[spend(1, recognized), form(1, apc),
                           form(1, product), form(1, idle)], publish_extent=True)


class APC11Extension(Component):
    source = (
        "Q9NYG5. PMC4991212 supports an APC11 RING exosite for "
        "acceptor ubiquitin with APC2 positioning UBE2S. Assume one "
        "engaged cyclin chain per APC/C-FZR1, with distributive "
        "recruitment on each K11 extension. Use unit-input 1 T "
        "capture and transfer and 2 T abortive binding. Compare "
        "Aurora A tagging at fixed FZR1 with varied UBE2S."
    )
    apc: Stock = reads_amount(U)
    current: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    orient = cycle(rate=association * apc * current,
                   per_cycle=[spend(1, apc), spend(1, current), form(1, held)])
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, apc), form(1, current)])
    add = cycle(rate=transfer * held * charged,
                per_cycle=[spend(1, held), spend(1, charged), form(1, apc),
                           form(1, product), form(1, idle)], publish_extent=True)


ube2c = cell.stock(cytosol, "free_ube2c", U)
ube2s = cell.stock(cytosol, "free_ube2s", U)
charged_c = cell.stock(cytosol, "ube2c_ub", U)
charged_s = cell.stock(cytosol, "ube2s_ub", U)
chain = tuple(cell.stock(cytosol, f"late_cyclin_b_ub_{i}", U) for i in range(1, 4))
stages = (cyclin, *chain, tagged)
# Include held in both ligase and cyclin balances. Each held species
# retains the same number of ubiquitins as the corresponding chain.
held = tuple(cell.stock(cytosol, f"apc11_late_cyclin_b_ub_{i}", U) for i in range(1, 4))
docked = cell.stock(cytosol, "apc2_fzr1_ube2c_ub", U)
recognized = cell.stock(cytosol, "apc10_fzr1_ube2c_ub_late_cyclin_b", U)
tag_b = (
    APC2Initiation(apc=active, current=cyclin, product=chain[0], docked=docked,
                   recognized=recognized, charged=charged_c, idle=ube2c).named("cyclin_b_transfer_1"),
    *(APC11Extension(apc=active, current=stages[i], held=held[i - 1], product=stages[i + 1],
                     charged=charged_s, idle=ube2s).named(f"cyclin_b_transfer_{i+1}")
      for i in range(1, 4)),
)


class AuroraRecognition(Component):
    source = (
        "R-HSA-174088, PMID 12446569. Transfer DAD-dependent D-box "
        "recognition to eligible human AURKA. One kinase per competent "
        "phospho-APC/C:Cdh1. Match late cyclin capture 1/(U T) and "
        "escape 0.5/T. Assume release 1 T after the fourth transfer."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    completed: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * ligase * client,
                 per_cycle=[spend(1, ligase), spend(1, client), form(1, bound)])
    detach = cycle(rate=escape * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, client)])
    separate = cycle(rate=release * completed,
                     per_cycle=[spend(1, completed), form(1, ligase), form(1, tagged)],
                     publish_extent=True)


class AuroraTransfer(Component):
    source = (
        "R-HSA-174195 specifies four ubiquitins. PMID 16413484 motivates "
        "testing the processive limit. Assume UBE2C initiation and three "
        "UBE2S transfers at the APC11 extension scale. No premature exit "
        "after initiation. Retain the completed complex until separation."
    )
    current: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=transfer * current * charged,
                per_cycle=[spend(1, current), spend(1, charged), form(1, product), form(1, idle)],
                publish_extent=True)


class CdcTwentyHandoff(Component):
    source = (
        "R-HSA-174105, PMID 16413484. Select displaced CDC20 and "
        "retain APC/C through four transfers as in AuroraTransfer. "
        "Borrow Aurora capture 1/(U T) and escape 0.5/T. Assume "
        "direct handoff to a free 26S slot at 1/(U T) with immediate "
        "chain recovery. Use pooled proteasome energy approximation. "
        "Compare late cyclin tagging and Ub return for UBA1 when "
        "slots are scarce. Bulk hepatocyte subunits do not fix "
        "mitotic complex abundance."
    )
    ligase: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    commit = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=on * ligase * displaced,
                    per_cycle=[spend(1, ligase), spend(1, displaced), form(1, bound)])
    escape = cycle(rate=off * bound,
                   per_cycle=[spend(1, bound), form(1, ligase), form(1, displaced)])
    handoff = cycle(rate=commit * mature * free,
                    per_cycle=[spend(1, mature), spend(1, free), form(1, occupied),
                               form(1, ligase), form(4, ub)], publish_extent=True)


# Each stage holds one APC/C-FZR1, one CDC20 and its index in Ub.
# Occupied and processed count only CDC20 among those three species.
cdc_stages = tuple(cell.stock(cytosol, f"apc_fzr1_cdc20_ub{i}", U) for i in range(5))
cdc_busy = cell.stock(cytosol, "proteasome_displaced_cdc20", U)
cdc_digested = cell.stock(cytosol, "displaced_cdc20_peptide_equivalents", U)


# Count each stage in APC and AURKA totals, index in Ub. After release
# pool the four Ub as one tag set with the FBXL7 route. Compare cyclin
# availability during UBE2S limitation and FBXL7 capture before loading.
selected_a = cell.stock(cytosol, "apc_cdh1_bound_aurka", U)
aurora_stages = (selected_a, *(cell.stock(cytosol, f"apc_aurka_ub{i}", U) for i in range(1, 5)))
tag_a = AuroraRecognition(ligase=active, client=aurora.client, bound=selected_a,
                          completed=aurora_stages[4], tagged=aurora.tagged).named("apc_tag_aurka")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_cyclin_b")


class CyclinRecovery(Component):
    source = (
        "R-HSA-174157. CDK1 and APC-CDC20 already return in "
        "l09_ccnb1.CyclinRelease. Assume all four ubiquitins are "
        "reusable at processing completion (0.75/T as in Process). "
        "Both APC routes spend four activated Ub. Count one RFPL1 "
        "donor package as four Ub per l09_rfpl1. Track four per "
        "tagged and occupied cyclin. Compare UBA1 recharging with "
        "limited proteasome availability at equal CDC20."
    )
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    products: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    completion = parameter(0.75 / T, nonnegative=True)
    release = cycle(rate=completion * bound,
                    per_cycle=[spend(1, bound), form(1, free), form(1, products), form(4, ub)],
                    publish_extent=True)


processing = CyclinRecovery(bound=occupied, free=p.free, products=products,
                            ub=ubiquitin).named("process_cyclin_b")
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
    p.Access(pool=active).named("apc_fzr1_access"),
    # Competent FZR1 is spent by four components: the coactivator exchange
    # here, the first cyclin A-CDK mark in l10_fzr1, the reloading of a bare
    # APC/C core in l06b_fzr1_dissociation and the direct loading onto a
    # coactivator-free core in l06_apc_fzr1. An earlier note here said the
    # ceiling was declared in l10_fzr1; it is not, that module carries no
    # policy at all, so the one policy is declared here with the stock.
    p.Access(pool=fzr1).named("competent_fzr1_access"),
    *(p.Access(pool=s).named(f"apc11_cyclin_access_{i}") for i, s in enumerate(held, 1)),
    p.Access(pool=docked).named("apc2_ube2c_access"),
    # Tagged cyclin now goes either to the proteasome or to the K11/K48
    # branching step of l09_apc_branched_chain. One policy, here with its owner.
    p.Access(pool=tagged).named("tagged_cyclin_b_access"),
    p.Access(pool=recognized).named("apc10_cyclin_access"),
    exchange, *tag_b, tag_a, delivery, processing,
    *(AuroraTransfer(current=aurora_stages[i], product=aurora_stages[i + 1],
                     charged=charged_s if i else charged_c, idle=ube2s if i else ube2c)
      .named(f"apc_aurka_add_{i + 1}") for i in range(4)),
    p.Access(pool=early).named("apc_cdc20_access"),
    p.Access(pool=selected_a).named("apc_aurka_access"),
    p.Access(pool=aurora.client).named("aurka_tagging_access"),
    synthesis(fzr1, 0 * U / T, source="Optional preactivated FZR1 cohort with no further input."),
    degradation(active, 0.1 / T, source="Assume same assembled lifetime as APC–CDC20."),
    CdcTwentyHandoff(ligase=active, displaced=cdc20, bound=cdc_stages[0], mature=cdc_stages[4],
                     free=p.free, occupied=cdc_busy, ub=ubiquitin),
    p.Access(pool=cdc_stages[0]).named("apc_fzr1_cdc20_access"),
    *(AuroraTransfer(current=cdc_stages[i], product=cdc_stages[i + 1],
                     charged=charged_s if i else charged_c, idle=ube2s if i else ube2c)
      .named(f"apc_cdc20_add_{i + 1}") for i in range(4)),
    p.Process(bound=cdc_busy, free=p.free, products=cdc_digested).named("process_displaced_cdc20"),
)
# Add an FZR1 pulse to engage the exchange. The initial residual cyclin is synthetic.
start: dict[Stock, Quantity] = {
    # Match UBE2R2 pulse size. Supply free ubiquitin with active FZR1.
    ube2c: 0.25 * U, ube2s: 0.25 * U, charged_c: 0 * U, charged_s: 0 * U,
    **{s: 0 * U for s in (*chain, *held, docked, recognized)},
    **{s: 0 * U for s in (*aurora_stages, *cdc_stages, cdc_busy, cdc_digested)},
    fzr1: 0 * U, active: 0 * U, cdc20: 0 * U, cyclin: 0.5 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
