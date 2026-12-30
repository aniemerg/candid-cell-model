"""Q99615. PMID 12853476 identifies Tpr2-stimulated Hsp90 client
release and Hsp70 ATPase activation in glucocorticoid receptor folding.
Resolve a return from the late complex to HSPA8. Each receptor has a
reserved negative response element for l10_nr3c1 bookkeeping, without
physical DNA contact during cytosolic folding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_nr3c1 import waiting
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorRecycling(Component):
    source = (
        "Assume one HSP90AA1 dimer per client, permissive late cofactors "
        "and one ATP per productive pass as for CDC37. DNAJC7 can instead "
        "release the client without HSP90 hydrolysis. Couple this to one "
        "HSPA8 ATP hydrolysis. Keep ADP until exchange. Assume 1 T at unit "
        "inputs for all steps and stable client. No fit to receptor yield."
    )
    client: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    load = cycle(rate=bind * client * dimer,
                 per_cycle=[move(1, client, late), spend(1, dimer)])
    fold = cycle(rate=finish * late * atp,
                 per_cycle=[move(1, late, competent), form(1, dimer),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)
    recycle = cycle(rate=handoff * late * helper * carrier * atp,
                    per_cycle=[move(1, late, early), form(1, dimer), spend(1, carrier),
                               spend(1, atp), form(1, pi)], publish_extent=True)
    reopen = cycle(rate=exchange * early,
                   per_cycle=[move(1, early, client), form(1, carrier), form(1, adp)])


client, early, late, helper = (
    cell.stock(cytosol, name, U) for name in (
        "folding_gr_client", "hspa8_adp_gr", "hsp90aa1_gr", "active_dnajc7",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=late).named("hsp90_gr_access"),
    ReceptorRecycling(client=client, late=late, early=early, dimer=empty, carrier=hspa8,
                      helper=helper, competent=waiting, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0 * U / T, source="Optional DNAJC7 pulse."),
    degradation(helper, 0.05 / T, source="Borrow HSPA8 free loss rate."),
)
# Replace waiting input with client and compare cortisol capture and
# LAMP2A presentation. Count early in HSPA8 and adenylates, late as
# two HSP90AA1. All client forms retain a receptor-site equivalent.
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, early, late, helper)}


# DNAJC7 (UniProt Q99615, GO:0001671) supplies the cytosol pool read by ReceptorRecycling.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_dnajc7 = measured_lifetime("DNAJC7", helper)
parts = life_dnajc7.renew(parts)
start.update(life_dnajc7.start)
expression_birth = expression_sources.replace_supply(
    parts, "DNAJC7", life_dnajc7.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
