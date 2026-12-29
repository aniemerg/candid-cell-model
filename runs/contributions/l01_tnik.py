"""Track TCF7L2 through phosphorylation and SUMO conjugation in either order.

At matched charged UBC9 and primed PIAS4, compare SUMO transfer during
a TNIK pulse. Count one TCF7L2 in all free and kinase-bound states.
Count one SUMO in the tagged substrate, tagged encounter complex and
doubly marked product. Do not infer a transcriptional response.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_pias4_sumo import primed, tcf, product, reaction
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class TcfEncounter(Component):
    source = (
        "Q9UKE5. PMC2776109 supports direct TCF4 binding and phosphorylation "
        "and crypt nuclear localization. PMID 20530691 Ser154. Assume "
        "1 T binding, escape and transfer at unit inputs, identical "
        "activity on either SUMO state, and temporary inaccessibility "
        "to PIAS4 while bound. Assume rapid nuclear ATP exchange."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * substrate * enzyme,
                 per_cycle=[move(1, substrate, bound), spend(1, enzyme)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, substrate), form(1, enzyme)])
    transfer = cycle(rate=turnover * bound * atp,
                     per_cycle=[move(1, bound, marked), form(1, enzyme), move(1, atp, adp)],
                     publish_extent=True)


class MarkedConjugation(Component):
    source = "Assume unchanged PIAS4 activity after phosphorylation and 2/T competing access."
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    kinases = share(kinase, capacity=ceiling * kinase, grant=proportional)
    substrates = share(plain, capacity=ceiling * plain, grant=proportional)
    transfer = cycle(rate=reaction.activity * ligase * donor * marked,
                     per_cycle=[move(1, donor, empty), move(1, marked, double)], publish_extent=True)


active, first, second, marked, double = (
    cell.stock(nucleus, name, U) for name in (
        "active_tnik", "tnik_tcf7l2", "tnik_sumo1_tcf7l2", "tcf7l2_ps154", "sumo1_tcf7l2_ps154",
    )
)
parts: tuple[Component, ...] = (
    TcfEncounter(enzyme=active, substrate=tcf, bound=first, marked=marked, atp=atp_c, adp=adp_c).named("tnik_plain"),
    TcfEncounter(enzyme=active, substrate=product, bound=second, marked=double, atp=atp_c, adp=adp_c).named("tnik_sumo"),
    MarkedConjugation(kinase=active, plain=tcf, ligase=primed, donor=charged, empty=free, marked=marked, double=double),
    synthesis(active, 0 * U / T, source="Optional nuclear TNIK pulse."),
    degradation(active, 0.1 / T, source="Assume PIAS4-like 10 T free site lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, first, second, marked, double)}
