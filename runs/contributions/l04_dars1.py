"""Asp-dependent entry into Q-sensitive translation.

Compare 0.05 vs 0.5 U of uncharged tRNA-Asp with 1 U cytosolic Asp
and 0.5 U moved from free ribosomes to waiting. Follow Q-sensitive
product and competing Asp consumption by CAD and adenylosuccinate
synthetase. Free + charged tRNA is conserved. Each delivery extent
accounts for one Asp in peptide and one ribosome passed downstream.
The optional pulse begins absent. No basal tRNA abundance inferred.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_aspg import asp
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_queuine import engaged
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AspCharging(Component):
    source = (
        "P14868 GO:0004815 IDA 176572, EC 6.1.1.12. PMID 7806521 "
        "human AspRS with mammalian tRNA-Asp shows EF1-alpha/GTP-dependent "
        "product release. Pool charging and handoff to a deliverable carrier "
        "with buffered factors. Borrow AARS1's illustrative low-occupancy "
        "1/T charging at unit substrates and enzyme. Use existing shared "
        "ATP and Asp allocation. No fit to single-turnover constants."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * enzyme * substrate * free * atp,
        per_cycle=[spend(1, substrate), spend(1, free), spend(1, atp),
                   form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class AspDelivery(Component):
    source = (
        "P14868 GO:0006422. Assume one limiting Asp before the modeled "
        "His/Asn step. Borrow WARS1 transit of 1/T at 0.5 U charged tRNA. "
        "GTP and subsequent elongation factors implicit."
    )
    waiting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * waiting * loaded,
        per_cycle=[spend(1, waiting), spend(1, loaded), form(1, free), form(1, downstream)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_dars1", U)
free = cell.stock(cytosol, "free_trna_asp", U)
charged = cell.stock(cytosol, "aspartyl_trna", U)
waiting = cell.stock(cytosol, "aspartate_waiting_80s", U)
charging = AspCharging(enzyme=active, substrate=asp, free=free, loaded=charged,
                       atp=atp_c, amp=amp, ppi=ppi).named("dars1_aspcharging")
delivery = AspDelivery(waiting=waiting, loaded=charged, free=free, downstream=engaged)
# DARS1 forms a 2-chain enzyme. Mature DARS1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
dars1_assembly = homomer(
    "DARS1", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P14868 (DARS1), RHEA:19649, PMID 23609930. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    charging, delivery,
    synthesis(dars1_assembly.chain, 0.05 * U / T, source="Balance synthetic 1 U DARS1 reference."),
    degradation(active, 0.05 / T, source="Assume same 20 T lifetime as AARS1."),
)
start: dict[Stock, Quantity] = {active: 1 * U, free: 0 * U, charged: 0 * U, waiting: 0 * U}


# DARS1 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "DARS1", dars1_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *dars1_assembly.parts)
start.update(dars1_assembly.start)
