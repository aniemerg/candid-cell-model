"""A CLTC translation pulse supplies competing A and B cohorts.
Compare AP2 seed and spindle assembly as light chains vary. Count
three heavy chains per hub through all loaded and incorporated states,
one CLTB per occupied leg and three per new exchangeable lattice unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_clta import hub
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class TriskelionSupply(Component):
    source = (
        "Q00610 PMID 16968737 three heavy and three light chains. "
        "PMIDs 7585943 and 17555534 recombinant hub and light chain "
        "stabilization. Assume rapid trimerization after limiting "
        "maturation at 1/T per nascent chain in a continuous cohort. "
        "Allow free hub dissociation at 0.25/T before stabilization. "
        "Use l11_clta vacancy rates. Restrict to homogeneous A or B "
        "trimers for tracking, B feeds l01_cltb mobilizable lattice "
        "and A retains l01_bridge routing. No measured isoform bias."
    )
    chain: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    light: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    maturation = parameter(1 / T, nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=maturation * chain / 3, per_cycle=[spend(3, chain), form(1, trimer)])
    split = cycle(rate=dissociation * trimer, per_cycle=[spend(1, trimer), form(3, chain)])
    first = cycle(rate=3 * binding * trimer * light, per_cycle=[move(1, trimer, single), spend(1, light)])
    second = cycle(rate=2 * binding * single * light, per_cycle=[move(1, single, double), spend(1, light)])
    third = cycle(rate=binding * double * light,
                  per_cycle=[move(1, double, complete), spend(1, light)], publish_extent=True)


message, inactive, engaged, chain, light, single, double = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cltc_mrna", "inactive_cltc_mrna", "cltc_ribosomes", "nascent_cltc",
        "available_cltb", "cltc_one_cltb", "cltc_two_cltb",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cltc_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_cltc"),
    Access(pool=hub).named("cltc_hub_choice"),
    Access(pool=light).named("cltb_loading_access"),
    # l11_mixed_triskelion loads CLTA onto these partly filled hubs beside
    # the homogeneous steps here. One policy each, owned with the stocks.
    Access(pool=single).named("cltc_one_cltb_access"),
    Access(pool=double).named("cltc_two_cltb_access"),
    Access(pool=chain).named("cltc_assembly_or_loss"),
    TriskelionSupply(chain=chain, trimer=hub, light=light, single=single, double=double, complete=lattice),
    degradation(chain, 0.1 / T, source="Borrow free adaptin 10 T lifetime for unassembled heavy chain."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
