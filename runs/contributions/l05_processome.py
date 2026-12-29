"""Follow both ribosomal coding regions of each captured Pol I precursor.

R03 CPX-2511 Description (ECO:0005547, inferred), human SSU processome
cryo-EM (PMID 34516797, PDB 7MQ8 and 7MQA). Separate pre- and post-A1
particles retain processing machinery until remodeling. Count one reusable
set of factors per particle, without assigning the unresolved (0) counts.
The nucleus includes the nucleolus here. A closed cohort of preassembled
sets represents stable processing capacity over the short comparison.
Their individual synthesis, loss and intermediate exchanges are unresolved.

U counts particle equivalents. Rates are illustrative, chosen for successive
steps to occur within several T. Structural data supply ordering, no timing.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_readiness, l07_sl1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Processome(Component):
    source = (
        "CPX-2511 Description and PMID 34516797. Pool folding into capture. "
        "Track the large-subunit coding regions together on release, without "
        "assigning the timing of their separation to A1. Spacers are implicit."
    )
    precursor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    folding = parameter(2 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    remodeling = parameter(1 / T, nonnegative=True)
    bind = cycle(
        rate=folding * precursor * available,
        per_cycle=[spend(1, precursor), spend(1, available), form(1, pre)],
    )
    cut = flow(source=pre, target=post, rate=cleavage * pre, publish_total=True)
    release = cycle(
        rate=remodeling * post,
        per_cycle=[spend(1, post), form(1, available), form(1, immature), form(1, remainder)],
        publish_extent=True,
    )


class SubunitSupply(Component):
    source = (
        "Human pre-40S cryo-EM, doi:10.1038/s41586-020-2929-x. Final steps "
        "occur in cytosol. Pool nuclear export and final processing into one "
        "delay with constant late factor availability. Reserve a spare 60S "
        "per mature 40S to count complete capacity, without physical joining."
    )
    immature: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    finish = flow(source=immature, target=mature, rate=transit * immature)
    reserve = cycle(
        rate=pairing * mature * spare,
        per_cycle=[spend(1, mature), spend(1, spare), form(1, waiting)],
        publish_extent=True,
    )


available = cell.stock(nucleus, "available_ssu_processome_sets", U)
pre = cell.stock(nucleus, "processome_pre_a1", U)
post = cell.stock(nucleus, "processome_post_a1", U)
immature = cell.stock(nucleus, "pre_40s", U)
remainder = cell.stock(nucleus, "large_subunit_rrna_sets", U)
mature = cell.stock(cytosol, "unpaired_40s", U)
spare = cell.stock(cytosol, "unpaired_60s", U)
processing = Processome(
    precursor=l07_sl1.pre_rrna, available=available, pre=pre, post=post,
    immature=immature, remainder=remainder,
)
supply = SubunitSupply(
    immature=immature, mature=mature, spare=spare, waiting=l05_readiness.waiting,
)
parts: tuple[Component, ...] = (processing, supply)
# One synthetic processing pool and no preexisting intermediates. Only
# explicitly supplied spare large subunits can expand cytosolic capacity.
start: dict[Stock, Quantity] = {
    available: 0.25 * U, pre: 0 * U, post: 0 * U, immature: 0 * U,
    remainder: 0 * U, mature: 0 * U, spare: 0 * U,
}
