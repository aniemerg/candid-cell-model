"""Q63HR2 RHEA:10684. Compare PIP3 available to ARAP2 at matched
insulin and IRS1 with or without TNS2. One IRS1 in each state, one
phosphate in each marked state and one PI3K in the docked state.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l03_sqstm1 import receptor as p62
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Process, free as proteasome
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_insr import active as receptor
from runs.contributions.l06_tek import path, pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pdgfra import EffectorBinding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class InsulinDockingSite(Component):
    source = (
        "PMID 23401856, muscle cell work supports IRS1 Y612 as a TNS2 "
        "substrate. Consider early phosphorylation cycles before IRS1 "
        "turnover. Assume p85 shields the bound site and other IRS1 sites "
        "are unavailable. Borrow PDGFRA docking and TEK lipid activity. "
        "Assume unit marking and removal hazards at unit inputs. Buffer "
        "water and proton. TNS2 amount includes membrane recruitment."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(marked, capacity=ceiling * marked, grant=proportional)
    kinase_access = share(available, capacity=ceiling * available, grant=proportional)
    mark = cycle(rate=marking * kinase * bare * atp,
                 per_cycle=[move(1, bare, marked), move(1, atp, adp)])
    erase = cycle(rate=removal * phosphatase * marked,
                  per_cycle=[move(1, marked, bare), form(1, pi)], publish_extent=True)
    signal = cycle(rate=path.conversion * bound * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class TensinDisposal(Component):
    source = (
        "PMID 25101860. Sequestered C1-Ten loses access to IRS1. "
        "Replace lumped TNS2 loss with one p62 cluster per captured "
        "unit at the prior 0.1/T hazard with unit p62. Assume one "
        "activated ubiquitin package per client, unit-input transfer "
        "and rapid p62 release for proteasomal delivery. Ligase unknown."
    )
    client: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    capture = parameter(0.1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    sequester = cycle(rate=capture * client * cluster,
                      per_cycle=[move(1, client, held), spend(1, cluster)])
    tag = cycle(rate=transfer * held * ligase * donor,
                per_cycle=[move(1, held, tagged), spend(1, donor), form(1, cluster)],
                publish_extent=True)


# Include held, tagged, busy and peptide equivalents in the TNS2 balance.
held, ligase, tagged, busy, products = (
    cell.stock(cytosol, "tns2_" + name, U) for name in
    ("sqstm1", "competent_e3", "tagged", "proteasome", "peptides")
)
active, bare, marked, bound = (
    cell.stock(cytosol, name, U) for name in (
        "membrane_active_tns2", "irs1_available", "irs1_py612", "irs1_py612_pi3k",
    )
)
parts: tuple[Component, ...] = (
    InsulinDockingSite(kinase=receptor, phosphatase=active, bare=bare, marked=marked,
                       available=free, bound=bound, lipid=pip2, product=pip3,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
    EffectorBinding(site=marked, free=free, bound=bound).named("irs1_pi3k"),
    synthesis(active, 0 * U / T, source="Optional initial TNS2 pulse."),
    TensinDisposal(client=active, cluster=p62, held=held, ligase=ligase, donor=donor, tagged=tagged),
    Delivery(extracted=tagged, available=proteasome, occupied=busy).named("deliver_tns2"),
    Process(bound=busy, free=proteasome, products=products).named("process_tns2"),
    synthesis(ligase, 0 * U / T, source="Optional effective active E3 supply."),
    degradation(ligase, 0.1 / T, source="Assume free lifetime 10 T as for praja2."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (active, bare, marked, bound, held, ligase, tagged, busy, products)
}
