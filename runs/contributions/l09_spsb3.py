"""Q6PJ21. PMID 29059170 cellular evidence for GSK3B-dependent
SNAIL recognition and turnover. Assume this route is available in
a conditional epithelial cohort. Only free SNAI1 competes with
AJUBA and PRC2 recruitment. Preserve WT1-driven synthesis. Count
one phosphate on captured, tagged, processing and peptide units.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_ajuba import factor
from runs.contributions.l02_frat1 import kinase
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l09_ube2f import active as core
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MarkAndCapture(Component):
    source = (
        "Resolve only the final licensing phosphorylation immediately "
        "followed by capture. Assume earlier priming permissive, rapid "
        "ATP exchange as in MITF and no free marked intermediate. "
        "Borrow MITF 1/(U² T) marking with 1 U half capture, and ASB9 "
        "1/(U T) transfer of one nuclear ubiquitin package."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * client * atp * ligase / (1 * U + ligase),
                 per_cycle=[move(1, client, bound), spend(1, ligase), move(1, atp, adp)])
    tag = cycle(rate=transfer * bound * donor,
                per_cycle=[move(1, bound, ligase), move(1, donor, tagged)], publish_extent=True)


adaptor, module, ligase, bound, tagged, busy, products = states = tuple(
    cell.stock(nucleus, name, U) for name in (
        "available_spsb3", "spsb3_elob_eloc", "active_crl5_spsb3", "crl5_spsb3_p_snai1",
        "tagged_p_snai1", "proteasome_p_snai1", "p_snai1_peptide_equivalents",
    )
)
# Borrow mobile Elongin exchange and ASB9 assembly. Assume rapid entry
# of activated CUL5-RBX2 and return on disassembly, one core per unit.
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("spsb3_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("spsb3_cul5"),
    MarkAndCapture(kinase=kinase, client=factor, ligase=ligase, atp=atp_c, adp=adp_c,
                   bound=bound, donor=nuclear_donor, tagged=tagged).named("spsb3_capture"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("spsb3_deliver_snai1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("spsb3_process_snai1"),
    *(Access(pool=s).named("spsb3_" + label + "_access")
      for s, label in ((adaptor, "free"), (module, "bc"), (ligase, "assembled"))),
    synthesis(adaptor, 0 * U / T, source="Optional nuclear SPSB3 pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow ASB9 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


# SPSB3 (UniProt Q6PJ21, GO:1990756) supplies the nucleus pool read by ElonginExchange.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SPSB3", adaptor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
