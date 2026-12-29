"""P05111 PMID 21353880. Follow a selected fully processed inhibin B
cohort with an ER pro-betaB pulse. PMC2586270 supports furin processing
of alpha and betaB in murine gonadotropes. Extrapolate to the gonadal
SF1 reporter, without assigning exclusive convertase specificity or
denying bioactivity to other alpha forms. Keep associated propeptides
with secreted dimers. No autocrine target assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l10_nr5a1 import rna
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class InhaEntry(entry.LuminalTransit):
    source = "Borrow SEC61 one T translocation, with signal removal and glycan supply implicit."


class InhibinDelivery(Component):
    source = (
        "Assume 1 T processing and export of reporter RNA and one T "
        "pairing at unit pro-betaB. Match collagen XIII furin capture "
        "and lump maturation into 2 T bound residence. Use 2 T secretion."
    )
    transcript: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(0.5 / T, nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    export = flow(source=transcript, target=template, rate=transit * transcript)
    assemble = cycle(rate=pairing * alpha * beta, per_cycle=[move(1, alpha, dimer), spend(1, beta)])
    capture = cycle(rate=docking * arrived * enzyme,
                    per_cycle=[move(1, arrived, held), spend(1, enzyme)])
    process = cycle(rate=cleavage * held, per_cycle=[move(1, held, ready), form(1, enzyme)])
    secrete = flow(source=ready, target=outside, rate=dispatch * ready, publish_total=True)


message, busy, alpha, beta, dimer, loaded, outbound, golgi, held, ready, outside = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "inha_template", "inha_sec61_80s", "er_pro_inha", "er_pro_inhbb", "er_pro_inhibin_b",
        "copii_inhibin_b", "outbound_inhibin_b", "golgi_pro_inhibin_b", "furin_inhibin_b",
        "golgi_inhibin_b", "external_inhibin_b",
    )
)
parts: tuple[Component, ...] = (
    InhaEntry(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=alpha),
    coat.Budding(cargo=dimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("inhibin_b_export"),
    InhibinDelivery(transcript=rna, template=message, alpha=alpha, beta=beta, dimer=dimer,
                    arrived=golgi, enzyme=furin, held=held, ready=ready, outside=outside),
)
# Vary SF1 at fixed betaB. Compare CDH1 processing. Each dimer retains
# one betaB and one alpha. Loaded holds a coat slot, held one furin.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
