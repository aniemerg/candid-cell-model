"""PMIDs 24870230, 38493148. Human Archease promotes RTCB-GMP
formation and excludes RNA during activation. Follow the nuclear
fraction available to Leu processing, with transient contact,
permissive Mn and DDX1 in the ligase allotment. Leave basal Tyr
processing as the lumped route. Both compete with PYROXD1 for
unloaded RTCB. Count loaded RTCB in the ligase and nucleotide
inventories, releasing GMP only when a pair joins. Compare Tyr
export and LARS1 charging as the Archease supply changes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rtcb import active, gtp
from runs.contributions.l05_dtd1 import ppi
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Activation(Component):
    source = "Split the former unit-partner 1 T turnover equally between activation and joining."
    factor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(2 / (U * U * T), nonnegative=True)
    activate = cycle(rate=transfer * factor * ligase * donor,
                     per_cycle=[move(1, ligase, product), spend(1, donor), form(1, released)],
                     publish_extent=True)


class ActivatedLigation(Component):
    source = "PMID 38493148. Assume 0.5 T at 1 U pairs and retain 1 T export."
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    ligate = cycle(rate=activity * loaded * pairs,
                   per_cycle=[move(1, pairs, joined), move(1, loaded, enzyme), form(1, spent)],
                   publish_extent=True)
    export = flow(source=joined, target=exported, rate=transport * joined, publish_total=True)


factor = cell.stock(nucleus, "available_archease", U)
loaded = cell.stock(nucleus, "rtcb_gmp", U)
parts: tuple[Component, ...] = (
    Activation(factor=factor, ligase=active, product=loaded, donor=gtp, released=ppi).named("archease_activation"),
    synthesis(factor, 0 * U / T, source="Conditional nuclear Archease pulse for Leu."),
    degradation(factor, 0.1 / T, source="Borrow free RTCB 10 T lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, loaded: 0 * U}
