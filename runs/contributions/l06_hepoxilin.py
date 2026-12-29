"""R-HSA-2161794, ALOX12 converts arachidonate to hepoxilin A3 and B3.
l11_alox12 makes the intermediate and says so in its first line: it is
the branch upstream of hepoxilins. Its 12S-HPETE then had no consumer.
This adds the second activity of the same enzyme, the hydroperoxide
isomerase step that turns that intermediate into the hepoxilins.

What limits the step: the 12S-HPETE made upstream, and with it
everything that limits that step, free arachidonate competing with free
DHA at the same site and the oxygen each oxygenation spends; and the
active ALOX12 pool itself, which this reaction shares with its own
oxygenase step and with the maresin branch of l10_alox12_maresin. How
the products are used next: nothing in this cell consumes them yet, so
they accumulate, and that is the honest state of the branch. The
trioxilins that soluble epoxide hydrolase would make from them are not
implemented, which is a gap rather than a zero, and the
hepoxilin-sensitive channels are not here either.

A and B are counted separately, since Reactome lists both products of
the same isomerisation, with an assumed equal split that no measurement
here supports: the isomer ratio is the replaceable part. The enzyme is
retained and no oxygen is spent, the oxidation having happened upstream.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import enzyme, product as hpete
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepoxilinSynthase(Component):
    source = (
        "R-HSA-2161794 with PMID 15123652 and PMID 11115402 as its "
        "references, as recalled and not re-read here: the "
        "platelet-type 12-lipoxygenase also acts as a hepoxilin "
        "synthase, isomerising 12S-HPETE to hepoxilin A3 and B3 "
        "without further oxygen. No rate is reported. Borrowed: the "
        "1/(U T) per-enzyme turnover of the oxygenase step in "
        "l11_alox12, so the second activity is as fast as the first "
        "at unit substrate, with the same 1 U half point. Assumed: an "
        "equal split between the A3 and B3 isomers, the enzyme "
        "retained, and no non-enzymatic decay of the hydroperoxide, "
        "which would compete with this step."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    split = parameter(0.5, within=(0, 1))
    _rate = turnover * enzyme * substrate / (half + substrate)
    make_a = cycle(rate=split * _rate, per_cycle=[spend(1, substrate), form(1, first)],
                   publish_extent=True)
    make_b = cycle(rate=(1 - split) * _rate, per_cycle=[spend(1, substrate), form(1, second)],
                   publish_extent=True)


# Owned here: the two hepoxilins. The enzyme and 12S-HPETE keep their
# owner (l11_alox12); the intermediate is spent here alone, so it needs
# no policy of its own.
first = cell.stock(cytosol, "hepoxilin_a3", U)
second = cell.stock(cytosol, "hepoxilin_b3", U)
parts: tuple[Component, ...] = (
    HepoxilinSynthase(enzyme=enzyme, substrate=hpete, first=first,
                      second=second).named("l06_hepoxilin_synthase"),
    Access(pool=first).named("l06_hepoxilin_a3_access"),
    Access(pool=second).named("l06_hepoxilin_b3_access"),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
