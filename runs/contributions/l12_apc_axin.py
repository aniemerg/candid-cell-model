"""P25054. Ranes et al., Mol Cell 2021 S1097276521005827,
human destruction complex reconstitution. Resolve an APC-facilitated
branch only. Approximate a polymeric scaffold by one APC site and
one Axin equivalent per client. Cytosolic CK1 alpha primes Ser45,
then GSK3 beta adds Thr41, Ser37 and Ser33 in a lumped encounter.
Assume rapid handoff into the existing beta-TrCP recognition route.
Keep junctional and nuclear clients outside this cytosolic route.

Vary APC at fixed Wnt receptor input. Compare Axin recruitment to
LRP6, CDH1 capture of beta-catenin and PER1 ligase availability.
Both bound forms hold one APC, Axin and CTNNB1. Primed carries one
phosphate and the released degron carries four through retirement.
One shared charged tag package per committed client.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ank3 import beta
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l09_btrc import PerRecognition, active as ligase, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import client as gsk3
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DestructionScaffold(Component):
    source = __doc__
    apc: Stock = reads_amount(U)
    axin: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    degron: Stock = reads_amount(U)
    ck1: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    # Assume dilute effective encounters on 1 T LRP6 timescale with
    # 2 T unproductive residence. Three sequential marks take 3 T at
    # unit inputs with ATP dependence of one limiting transfer.
    limit = parameter(2 / T, nonnegative=True)
    access = share(captured, capacity=limit * captured, grant=proportional)
    available = share(apc, capacity=limit * apc, grant=proportional)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=bind * apc * axin * beta,
                    per_cycle=[move(1, beta, captured), spend(1, apc), spend(1, axin)])
    release = cycle(rate=off * captured,
                    per_cycle=[move(1, captured, beta), form(1, apc), form(1, axin)])
    prime = cycle(rate=activity * ck1 * atp * captured,
                  per_cycle=[move(1, captured, primed), move(1, atp, adp)])
    complete = cycle(rate=activity * gsk * atp * primed / 3, publish_extent=True,
                     per_cycle=[move(1, primed, degron), move(3, atp, adp), form(1, apc), form(1, axin)])


class CateninRecognition(PerRecognition):
    source = "Borrow PER1 recognition and reversible ligase capture for phosphorylated CTNNB1."


apc, ck1, captured, primed, degron, bound, tagged, busy, retired = (
    cell.stock(cytosol, name, U) for name in (
        "available_apc_catenin_sites", "cytosolic_ck1_alpha", "apc_axin_ctnnb1",
        "apc_axin_ctnnb1_ps45", "ctnnb1_four_site_degron", "scf_btrc_ctnnb1",
        "tagged_ctnnb1", "proteasome_ctnnb1", "retired_ctnnb1",
    )
)
parts: tuple[Component, ...] = (
    DestructionScaffold(apc=apc, axin=axin, beta=beta, captured=captured, primed=primed,
                        degron=degron, ck1=ck1, gsk=gsk3, atp=atp_c, adp=adp_c),
    CateninRecognition(ligase=ligase, client=degron, bound=bound, package=donor, tagged=tagged),
    Access(pool=bound).named("bound_cytosolic_ctnnb1_access"),
    # Wnt-driven CRBN tagging in l09_crbn_ck1a draws on the same kinase pool
    # as the loss below, which now stands for the routes needing no ligase.
    Access(pool=ck1).named("cytosolic_ck1_alpha_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_cytosolic_ctnnb1"),
    Process(bound=busy, free=free, products=retired).named("process_cytosolic_ctnnb1"),
    synthesis(apc, 0 * U / T, source="Conditional pulse of free APC sites."),
    degradation(apc, 0.05 / T, source="Assume 20 T free lifetime, protected while occupied."),
    synthesis(ck1, 0.1 * U / T, source="Unit pool distinct from membrane CK1."),
    degradation(ck1, 0.1 / T, source="Borrow LRP6 kinase lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apc, captured, primed, degron, bound, tagged, busy, retired)}
start[ck1] = 1 * U
