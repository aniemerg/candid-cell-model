"""O00192, PMID 10725230 and PMC4007437 Fig 7. ARVCF binds
cadherin and associates with nuclear RNA processing complexes. In
HEK cells lower ARVCF increased MYL6 exon 6 inclusion. Test whether
capture on the same CDH1 cohort as p120 can lower nuclear ARVCF
and bias maturation toward inclusion. This coupling is hypothetical.
Each retained form holds one CDH1:CTNNB1 pair and one ARVCF.
Precursor plus both processed RNAs conserves transcript count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ank3 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ArvcfPartition(Component):
    source = (
        "Transfer p120 binding 1/(U T) and 4 T residence. Assume equal "
        "1/T shuttling and equal basal processing rates totaling 1/T. "
        "Nuclear ARVCF represents available RNP activity, with 1 U "
        "assumed half-effect for bias toward skipping. No change to "
        "total processing speed or inference of direct RNA binding."
    )
    mobile: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    choice = share(precursor, capacity=limit * precursor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    shuttle = parameter(1 / T, nonnegative=True)
    basal = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * mobile * surface,
                 per_cycle=[move(1, mobile, attached), spend(1, surface)])
    detach = cycle(rate=off * attached, per_cycle=[move(1, attached, mobile), form(1, surface)])
    enter = flow(source=mobile, target=nuclear, rate=shuttle * mobile)
    exit_nucleus = flow(source=nuclear, target=mobile, rate=shuttle * nuclear)
    include = flow(source=precursor, target=long,
                   rate=basal * precursor * half / (half + nuclear), publish_total=True)
    skip = flow(source=precursor, target=short,
                rate=basal * precursor * (half + 2 * nuclear) / (half + nuclear), publish_total=True)


mobile = cell.stock(cytosol, "mobile_arvcf", U)
attached = cell.stock(cytosol, "arvcf_cdh1_ctnnb1", U)
nuclear, pre, long, short = tuple(cell.stock(nucleus, name, U) for name in (
    "nuclear_arvcf", "myl6_pre_mrna", "myl6_exon6_included", "myl6_exon6_skipped",
))
parts: tuple[Component, ...] = (
    ArvcfPartition(mobile=mobile, surface=pair, attached=attached, nuclear=nuclear,
                   precursor=pre, long=long, short=short),
    synthesis(mobile, 0 * U / T, source="Optional ARVCF expression with MYL6 precursor pulse."),
    degradation(mobile, 0.05 / T, source="Illustrative free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, attached, nuclear, pre, long, short)}
