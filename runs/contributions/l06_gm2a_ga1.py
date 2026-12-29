"""R-HSA-9840795, beta-galactosidase hydrolyzes GM2A:GA1 to GM2A:GA2.
l09_ga1 already cuts lysosomal GA1 to GA2 and on to lactosylceramide
with the enzymes alone. Reactome's reaction is the activator-bound
form, and GM2A is the activator this cell already has: it presents GM2
(l02_gm2a), GM1 (l09_gm1) and SM2 (l02_hexs) to their hydrolases. This
adds the GA1 branch, so the neutral lipid can take either route.

What limits the step: free GM2A, shared with those three lipids, and
the lysosomal GA1 pool, now also drawn on by the direct cut in l09_ga1;
then GLB1, shared with GM1 removal and the other terminal galactose
reactions of l09_gla. How the product is used next: GM2A keeps hold of
GA2 through the galactose cut, as the event states, and lets go only
when HexB takes the GalNAc, giving lactosylceramide and one released
GalNAc; that sugar leaves on the l02_gm2a export and is salvaged by
GALK2, so a carrier-assisted cut returns both the activator and a
hexosamine to the cell.

The inlet is open: this cell has no ganglioside sialidase, so
lysosomal GA1 arrives by the Golgi route of l09_ga1 or as a pulse.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_gm2a import carrier, released
from runs.contributions.l09_ga1 import lumen
from runs.contributions.l09_gla import glb1, laccer, lysosome, sugar
from runs.contributions.l09_hexb import dimer
from runs.nuclear_inventory import cell


class ActivatorPresentation(Component):
    source = (
        "PMID 15714521, the event's reference, supports GM2 activator "
        "binding and presentation of neutral glycosphingolipids as "
        "well as gangliosides, as recalled and not re-read here; no "
        "affinity or rate is taken from it. Reactome R-HSA-9840795 "
        "keeps the activator bound across the galactose cut and lists "
        "GLB1L, GLB1L2 and GLB1L3 as the catalyst group. Assumed: "
        "GLB1, the beta-galactosidase this cell has and the one "
        "l09_ga1 and l09_gm1 already use, stands for that group, "
        "whose activity on these lipids is not established. Borrowed: "
        "1/(U T) capture and the 1/T turnover at a 0.5 U "
        "carrier-bound midpoint of the GM1 and SM2 presentations, and "
        "the HexB cut of GA2 from l09_ga1. One lipid per activator, "
        "one galactose then one GalNAc per backbone, acidity and "
        "water buffered."
    )
    lipid: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    galactosidase: Stock = reads_amount(U)
    hexosaminidase: Stock = reads_amount(U)
    galactose: Stock = reads_amount(U)
    hexosamine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(0.5 * U, within=(0.001, 1000))
    bind = cycle(rate=capture * lipid * carrier,
                 per_cycle=[move(1, lipid, first), spend(1, carrier)])
    debranch = cycle(rate=turnover * galactosidase * first / (half + first),
                     per_cycle=[move(1, first, second), form(1, galactose)],
                     publish_extent=True)
    finish = cycle(rate=turnover * hexosaminidase * second / (half + second),
                   per_cycle=[spend(1, second), form(1, product), form(1, hexosamine),
                              form(1, carrier)],
                   publish_extent=True)


# Owned here: the two activator-bound states. GA1 keeps its owner
# (l09_ga1), where its policy is added with this change; the GM2A
# carrier keeps l02_gm2a with its one policy in l02_hexs; GLB1, HexB,
# lysosomal galactose, released GalNAc and lactosylceramide keep theirs.
first = cell.stock(lysosome, "gm2a_with_ga1", U)
second = cell.stock(lysosome, "gm2a_with_ga2", U)
parts: tuple[Component, ...] = (
    ActivatorPresentation(lipid=lumen, carrier=carrier, first=first, second=second,
                          galactosidase=glb1, hexosaminidase=dimer, galactose=sugar,
                          hexosamine=released, product=laccer).named("l06_gm2a_ga1_presentation"),
)
# Each bound state holds one activator and one backbone, counted in both.
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
