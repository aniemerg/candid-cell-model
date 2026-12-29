"""Two illustrative RNA cohorts from one productive Pol II pool.

R03 Gene Names (primary) P60709 and P05091 identify ACTB and ALDH2.
CPX-891 Description (ECO:0000353) connects Pol II elongation to RNA
processing. Assign gene identity at completion as a pooled approximation.
Neither locus-specific regulation nor relative expression is known here.
Rates, effective locus weights and initial conditions are invented.
"""

from cellmodel import Component, Quantity, Stock, T, U, external, flow, function, parameter, reads_amount
from runs import accessibility as ac
from runs import expression_inventory as inventory
from runs.nuclear_inventory import cell, nucleus


@function(units_of="productive")
def allocated(productive: Quantity, available: Quantity, competitor: Quantity) -> Quantity:
    return productive * available / (available + competitor + 1 * U)


class Transcript(Component):
    source = (
        "R03 CPX-26448 Description (ECO:0000353) describes a pre-catalytic "
        "spliceosome stage. Lump the whole maturation path into one delay. "
        "CPX-682 and CPX-2433 Descriptions (both ECO:0005546, paralogy) "
        "motivate generic export of mature RNA without assigning either "
        "complex to these transcripts. Ignore nuclear losses and isoforms."
    )
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    unavailable: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)

    # Independent locus gates read global chromatin without consuming it.
    activation = parameter(1 / (U * T), nonnegative=True)
    silencing = parameter(0.1 / (U * T), nonnegative=True)
    activate = flow(source=unavailable, target=available, rate=activation * opened * unavailable)
    silence = flow(source=available, target=unavailable, rate=silencing * closed * available)

    # recycle is the sole, unconstrained exit from productive Pol II. Reuse
    # its bound parameter so turnover overrides propagate to every cohort.
    # One completion gives one RNA equivalent. Other genes have weight 1 U.
    transcribe = flow(
        source=external("implicit_nucleotides"), target=precursor,
        rate=ac.elongation.turnover * allocated.of(productive, available, competitor),
        publish_total=True,
    )
    maturation = parameter(1 / T, nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    process = flow(source=precursor, target=mature, rate=maturation * precursor, publish_total=True)
    export = flow(source=mature, target=cytosolic, rate=transport * mature, publish_total=True)


actb_available = cell.stock(nucleus, "actb_available", U)
aldh2_available = cell.stock(nucleus, "aldh2_available", U)


def locus(name: str, available: Stock, competitor: Stock, cytosolic: Stock) -> Transcript:
    return Transcript(
        opened=ac.opened, closed=ac.closed, productive=ac.productive,
        unavailable=cell.stock(nucleus, f"{name}_unavailable", U),
        available=available, competitor=competitor,
        precursor=cell.stock(nucleus, f"{name}_pre_mrna", U),
        mature=cell.stock(nucleus, f"{name}_mature_mrna", U),
        cytosolic=cytosolic,
    ).named(name)


actb = locus("actb", actb_available, aldh2_available, inventory.actb_mrna)
aldh2 = locus("aldh2", aldh2_available, actb_available, inventory.aldh2_mrna)
parts: tuple[Component, ...] = (actb, aldh2)
# Start with both gates shut and empty new cohorts. The 2:1 weighting
# distinguishes the toy loci without implying copy number or measured bias.
start: dict[Stock, Quantity] = {
    actb.unavailable: 2 * U, aldh2.unavailable: 1 * U,
    actb.available: 0 * U, aldh2.available: 0 * U,
    actb.precursor: 0 * U, aldh2.precursor: 0 * U,
    actb.mature: 0 * U, aldh2.mature: 0 * U,
}
