"""OmniPath P14635 to P30291, PMID 23051732.
At fixed WEE1 vary mobile PLK1 and compare cyclin B1-CDK1
availability for RNMT and proteasome demand. Count one WEE1
and one phosphate after priming, two after PLK1 through disposal.
Bound WEE1 holds one ligase, busy WEE1 one proteasome. Restrict
to a late mitotic pulse with access to common turnover machinery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_wee1 as wee, l05_cdc25a as g1
from runs.contributions.l01_gravin import free as plk1
from runs.contributions.l09_btrc import PerRecognition, active, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class DegronTransfer(wee.MitoticWeeOne):
    source = (
        "PMID 15070733 human WEE1 Ser123 by cyclin B1-CDK1 and "
        "Ser53 by PLK1. Resolve this order only. Borrow WEE1 "
        "unit-input 1/T ATP transfer for each. Assume dual marking "
        "permits SCF-BTRC capture and rapid mitotic access to free "
        "PLK1 and SCF. Ignore erasure over this short window."
    )


class RetainedActivity(wee.MitoticWeeOne):
    source = (
        "PMC3510014. Human CDK1 marking alone need not disable WEE1 "
        "catalysis. Keep l06_wee1 inhibitory activity until capture, "
        "including on coexisting cyclin E-CDK2 if supplied."
    )


primed, double, held, tagged, busy, products = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "wee1_ps123", "wee1_ps123_ps53", "btrc_wee1", "tagged_wee1",
        "proteasome_wee1", "wee1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    DegronTransfer(enzyme=wee.pair, competent=wee.active, inhibited=primed,
                   donor=wee.atp_c, spent=wee.adp_c).named("cdk1_wee1_s123"),
    DegronTransfer(enzyme=plk1, competent=primed, inhibited=double,
                   donor=wee.atp_c, spent=wee.adp_c).named("plk1_wee1_s53"),
    *(RetainedActivity(enzyme=state, competent=target.pair, inhibited=target.inhibited,
                       donor=wee.atp_c, spent=wee.adp_c).named(f"wee1_p{i}_cdk{j}")
      for i, state in enumerate((primed, double), 1) for j, target in enumerate((wee, g1), 1)),
    PerRecognition(ligase=active, client=double, bound=held, package=donor,
                   tagged=tagged).named("recognize_wee1"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_wee1"),
    Process(bound=busy, free=free, products=products).named("process_wee1"),
    *(Access(pool=state).named("wee1_" + label + "_access") for state, label in (
        (wee.active, "free"), (primed, "first"), (double, "double"), (held, "held"),
    )),
    *(degradation(state, 0.1 / T, source="Retain basal free WEE1 loss before ligase capture.")
      for state in (primed, double)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
