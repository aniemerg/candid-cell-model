"""USP13 and OTUD3 strip polyubiquitinated PTEN and return it to work.

Reactome R-HSA-6807206 (release 99, cytosol): USP13 (Q92995) or OTUD3
(Q5T2D3) removes the chain from PolyUb-PTEN. PMID 24270891 (human
breast cancer cells): USP13 binds PTEN, deubiquitinates and stabilizes
it. PMID 26280536 (human cells and mice): OTUD3 binds PTEN, removes
its polyubiquitin and raises PTEN amount. Neither gives a rate.

Continue from the PolyUb-PTEN of l09_stub1_pten, which carries one
PTEN and the three ubiquitins it was charged with. Either enzyme
docks one tagged PTEN, then cuts. The cut returns unmodified PTEN to
the stock that hydrolyses PIP3 in l05_frk, three ubiquitin to the
free pool that UBA1 and UBA6 load, and the enzyme. The USP13 of
l09_usp13 is an optional pulse shared with BECN1 and USP10. The
OTUD3 of l09_otud3 is present at baseline and shared with free
K6 and K11 dimers, which now compete with PTEN for it.

This step is itself the reuse route. Proteasomal loss of
PolyUb-PTEN (R-HSA-8850992) is not built yet, so for now nothing
competes for the tagged stock and every tagged PTEN returns in
time. The outcome that matters until then is the delay and the
enzyme held. Silent without the STUB1 pulse that makes tagged PTEN.

Compare PIP3, free PTEN and dimer recovery at equal STUB1 across
USP13 pulses and OTUD3 supply. Count PTEN and three ubiquitin in
each enzyme-held stock. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_mir137 import protein
from runs.contributions.l09_otud3 import active as otud3
from runs.contributions.l09_stub1_pten import tagged
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_usp13 import active as usp13
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PtenChainRemoval(Component):
    source = (
        "R-HSA-6807206. Assumed coefficients, the same for both "
        "enzymes since no relative efficiency is reported: 1/(U T) "
        "capture, 0.5/T escape and 1 T cleavage, the values of the "
        "other USP13 and OTUD3 clients. Water buffered. Three "
        "ubiquitin leave as monomers, matching what tagging spent."
    )
    enzyme: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * enzyme * tagged,
                 per_cycle=[move(1, enzyme, bound), spend(1, tagged)])
    escape = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, enzyme), form(1, tagged)])
    cut = cycle(rate=turnover * bound,
                per_cycle=[move(1, bound, enzyme), form(1, restored), form(3, monomer)],
                publish_extent=True)


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, enzyme in (("usp13", usp13), ("otud3", otud3)):
    bound = cell.stock(cytosol, label + "_polyub_pten", U)
    parts += (
        PtenChainRemoval(enzyme=enzyme, tagged=tagged, bound=bound, restored=protein,
                         monomer=ubiquitin).named("l09_" + label + "_pten_chain_removal"),
    )
    start[bound] = 0 * U
