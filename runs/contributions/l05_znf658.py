"""Q5TYW1 PMID 25582195, zinc-responsive SLC30A5 and SLC30A10
transcripts and promoter reporters in human Caco-2 cells. Assume
one equivalent of nuclear ZNF658 per occupied ZTRE. Exchangeable
zinc signals occupancy with 0.25 U midpoint borrowed from ZnT5
tracer scale. No zinc atom transfer or direct binding inferred.
Compare a finite ZNF658 pulse at matched promoter amounts. Two
promoters compete for free repressor. Link relative mature mRNA
to existing carrier supply, pooling RNA processing, translation
and assembly with permissive ZnT6 and ZnT4. No second supply.

At 1 U unrepressed promoter, use 0.25 U/T effective transcription
and shared message shortening scale 0.25/T for a steady 1 U
preexisting template. Existing transporter turnover is slower.
Assume 1/T encounters at unit factor and saturating zinc, 2 T
occupancy. Count ZNF658 across both promoters and free pool.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l08_zinc as lys, l11_znt5 as golgi
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol
from runs.protein_turnover import Synthesis


class ZincResponse(Component):
    source = __doc__
    replacement: Flow = reads_flow(U / T)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transcription = parameter(0.25 / T, nonnegative=True)
    decay = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=encounter * free * factor * zinc / (zinc + 0.25 * U),
                 per_cycle=[spend(1, free), spend(1, factor), form(1, occupied)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[spend(1, occupied), form(1, free), form(1, factor)])
    write = flow(source=external("implicit_rna_precursors"), target=message,
                 rate=transcription * free, publish_total=True)
    clear = flow(source=message, target=external("rna_fragments"), rate=decay * message)
    regulate = control(target=replacement, replace=replacement.baseline * message / (1 * U))


class FactorAccess(Component):
    source = "Assume both promoters can jointly recruit two pools per T."
    factor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=ceiling * factor, grant=proportional)


factor = cell.stock(nucleus, "free_znf658", U)
lys_supply = next(p for p in lys.parts if isinstance(p, Synthesis) and p.protein is lys.carrier)
sites = {
    gene: (cell.stock(nucleus, gene + "_ztre", U), cell.stock(nucleus, gene + "_znf658", U),
           cell.stock(cytosol, gene + "_mrna", U))
    for gene in ("slc30a5", "slc30a10")
}
parts: tuple[Component, ...] = (
    FactorAccess(factor=factor).named("znf658_factoraccess"),
    *(ZincResponse(replacement=supply.produce, free=sites[gene][0], occupied=sites[gene][1],
                   factor=factor, zinc=lys.mobile, message=sites[gene][2]).named(gene + "_feedback")
      for gene, supply in (("slc30a5", golgi.supply), ("slc30a10", lys_supply))),
)
start: dict[Stock, Quantity] = {
    factor: 0 * U,
    **{s: amount * U for group in sites.values() for s, amount in zip(group, (1, 0, 1))},
}
