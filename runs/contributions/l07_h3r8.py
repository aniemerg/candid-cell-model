"""A G1 nuclear PRMT5 cohort shares cyclin D1-CDK4 with UBTF and RB1.

R-HSA-5205799, PMID 15485929 identify mature H3R8. PMID 20951943
motivates the WDR77 Thr5 phosphorylation step. Resolve one competent
site per PRMT5-WDR77 unit and one kinase per occupied unit. This pulse
is distinct from cytosolic CLNS1A complexes and excludes COPRS.
Ignore basal activity to isolate the phosphorylation-dependent increment.

Bound kinase is temporarily unavailable for UBTF activation. Include
the assembled writer in both kinase and PRMT5 balances. One ATP pays
for activation only, with reversible kinase release afterwards.
Two SAM yield two SAH per newly symmetric dimethyl site. Assign
a subset of existing tails at R8 independently of K9 modification.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_prmt5 import SmTransfer
from runs.contributions.l05_ubtf import active as kinase, atp_c, adp_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class UnprimedWdr77Binding(BAF45Binding):
    source = (
        "R-HSA-3215385 starts with the unphosphorylated assembly. Borrow "
        "1/(U T) association and 0.5/T dissociation from primed exchange. "
        "At low ATP this intermediate can still restrict UBTF phosphorylation."
    )


class Wdr77Activation(Component):
    source = "Assume 1/T at unit ATP after kinase capture. Buffer protons and other partners."
    intermediate: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    activate = cycle(rate=k * intermediate * atp,
                     per_cycle=[move(1, intermediate, assembled),
                                move(1, atp, adp)], publish_extent=True)


class Wdr77Exchange(BAF45Binding):
    source = "Assume prephosphorylated complex can rebind CDK4 at 1/(U T), with 2 T residence."


class R8Writing(SmTransfer):
    source = "R-HSA-5205799. Borrow SmD1 0.25/(U² T) for each transfer by the nuclear assembly."


scaffold = cell.stock(nucleus, "prmt5_wdr77", U)
intermediate = cell.stock(nucleus, "ccnd1_cdk4_prmt5_wdr77", U)
primed = cell.stock(nucleus, "prmt5_pt5_wdr77", U)
active = cell.stock(nucleus, "ccnd1_cdk4_prmt5_pt5_wdr77", U)
bare, mono, symmetric = (cell.stock(nucleus, "h3r8_" + x, U) for x in ("free", "me1", "me2s"))
parts: tuple[Component, ...] = (
    UnprimedWdr77Binding(scaffold=scaffold, partner=kinase, assembled=intermediate),
    RemodelerAccess(pool=intermediate).named("unprimed_wdr77_access"),
    Wdr77Activation(intermediate=intermediate, assembled=active, atp=atp_c, adp=adp_c),
    Wdr77Exchange(scaffold=primed, partner=kinase, assembled=active),
    *(R8Writing(enzyme=active, donor=sam, spent=sah, substrate=x, product=y).named(name)
      for x, y, name in ((bare, mono, "r8_first"), (mono, symmetric, "r8_second"))),
    *(RemodelerAccess(pool=s).named("r8_access_" + s.key.replace(".", "_"))
      for s in (scaffold, primed, kinase)),
    synthesis(scaffold, 0 * U / T, source="Optional nuclear PRMT5-WDR77 pulse."),
    *(degradation(s, 0.1 / T, source="Borrow free PRMT5 10 T lifetime. Bound assembly protected.")
      for s in (scaffold, primed)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, intermediate, primed, active, bare, mono, symmetric)}
