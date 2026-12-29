"""P35754 GLRX and P68133 ACTA1. The step behind the reported positive
effect is deglutathionylation: glutaredoxin takes the glutathione off a
glutathionylated actin cysteine and returns the monomer to the
polymerization-competent pool. What changes downstream is the thin
filament: recovered monomer rejoins the ADP-actin pool of l12_acta1,
which feeds NRAP-guided fibrillar assembly and, through it, the
troponin and tropomyosin decoration routes. Two shared quantities are
spent: one GSH per actin recovered, and the GLRX sites that l05_glrx
also uses for dehydroascorbate.

PMID 12556467 is the record for this edge and was not read here. The
step written is the established chemistry it stands for: actin is
reversibly glutathionylated on a reactive cysteine, the modified
monomer polymerizes poorly, and glutaredoxin reverses it. Borrowed,
not measured: that chemistry for ACTA1, whose record names the
skeletal isoform while the original work was on a cytoplasmic actin.
Measured only in the enzyme this file reuses: the GLRX turnover of
l05_glrx, 2/T, taken unchanged here.

Mechanism and accounting. Monothiol glutaredoxin catalysis, so one
glutathionylated actin plus one GSH gives one free monomer and one
GSSG, and the enzyme is retained. That keeps the glutathione balance
closed with the existing GSR route, which restores GSSG at one NADPH.

The glutathionylated pool is supplied, not made: this cell has no
oxidant route that modifies actin, so the forward reaction is an
unknown and not a zero, and a later file can add it onto this stock.
Protons buffered, as in l05_glrx. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_clic1 import gsh, gssg
from runs.contributions.l05_glrx import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_acta1 import monomer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActinDeglutathionylation(Component):
    source = (
        "Record not read here; the chemistry is the established "
        "reversible actin glutathionylation and its glutaredoxin "
        "reversal. Reuse the l05_glrx enzyme and its 2/T turnover at "
        "saturation, with the same 1 U local scale, so actin and "
        "dehydroascorbate compete for one enzyme pool. Assumed "
        "saturation in GSH at the same 1 U scale rather than the "
        "2 mM figure that file cites for its own substrate, since "
        "no protein-substrate constant is transferred. One GSH in, "
        "one GSSG out, enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    gssg: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    reduce = cycle(
        rate=turnover * enzyme * modified / (half + modified) * gsh / (half + gsh),
        per_cycle=[move(1, modified, recovered), spend(1, gsh), form(1, gssg)],
        publish_extent=True,
    )


# Owned here: the glutathionylated monomer. The GLRX sites keep their
# owner, l05_glrx, and are read and retained by both routes, so they
# need no allocation. GSH keeps its owner and its one policy
# (cytosolic_gsh_access in l06_cth). The ADP-actin monomer and GSSG are
# only added to here.
modified = cell.stock(cytosol, "glutathionylated_acta1", U)
parts: tuple[Component, ...] = (
    ActinDeglutathionylation(enzyme=active, modified=modified, gsh=gsh, recovered=monomer,
                             gssg=gssg).named("l01_glrx_deglutathionylates_acta1"),
    Access(pool=modified).named("l01_glutathionylated_acta1_access"),
)
start: dict[Stock, Quantity] = {modified: 0 * U}
