"""A polyamine pulse competes with methyl transfer for nucleocytosolic SAM.

Supply extracellular putrescine and mature AMD1 together (1 U each) to
compare different carrier pools. The default omits this additional route.
Track outside + inside + spermidine. Each SAM used releases one CO2 and
remains represented by dcSAM or MTA, following the rapid exchange convention
of l04_elp3. Omit protons, amino-group protonation and counterion buffering.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l03_bbox1 import gas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PolyamineEntry(Component):
    source = (
        "R03 Q5BKX6 rows 465008 and 465019 (IDA). PMID 40836097, "
        "polyamine uptake in cells expressing human SLC45A4. Assume net "
        "inward transport at fixed permissive pH, without assigning a "
        "proton stoichiometry. Choose a one-T entry time at unit carrier."
    )
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=activity * carrier * outside, publish_total=True)


class PolyamineSynthesis(Component):
    source = (
        "PMID 10378277 human processed AMD1. Use supplied active fraction "
        "with any allosteric effects implicit. UniProt P19623 and PMID "
        "17585781 human spermidine synthase: kcat 1.9/s at pH 7.5 and "
        "37 C. Use stoichiometry only. Assume one U/T at 4 U SAM or "
        "unit SRM substrates, without mapping seconds to T."
    )
    decarboxylase: Stock = reads_amount(U)
    synthase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    putrescine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activation = parameter(0.25 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activation * decarboxylase * donor,
        per_cycle=[spend(1, donor), form(1, gas), form(1, activated)],
        publish_extent=True,
    )
    convert = cycle(
        rate=transfer * synthase * putrescine * activated,
        per_cycle=[spend(1, putrescine), spend(1, activated), form(1, product), form(1, spent)],
        publish_extent=True,
    )


carrier = cell.stock(cytosol, "surface_slc45a4", U)
outside = cell.stock(cytosol, "putrescine_outside", U)
inside = cell.stock(cytosol, "putrescine", U)
amd1 = cell.stock(cytosol, "processed_amd1", U)
srm = cell.stock(cytosol, "active_srm", U)
dc_sam = cell.stock(cytosol, "decarboxylated_sam", U)
spermidine = cell.stock(cytosol, "spermidine", U)
transport = PolyamineEntry(carrier=carrier, outside=outside, inside=inside)
production = PolyamineSynthesis(
    decarboxylase=amd1, synthase=srm, donor=sam, gas=gas, activated=dc_sam,
    putrescine=inside, product=spermidine, spent=mta,
)
parts: tuple[Component, ...] = (
    transport, production,
    *(part for protein in (carrier, amd1, srm) for part in (
        synthesis(protein, 0 * U / T, source="Short pulse without protein replenishment."),
        degradation(protein, 0.1 / T, source="Assumed lifetime ten times unit entry duration."),
    )),
)
start: dict[Stock, Quantity] = {
    carrier: 1 * U, outside: 0 * U, inside: 0 * U, amd1: 0 * U,
    srm: 1 * U, dc_sam: 0 * U, spermidine: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_srm = measured_lifetime("SRM", srm)
parts = life_srm.renew(parts)
start.update(life_srm.start)
