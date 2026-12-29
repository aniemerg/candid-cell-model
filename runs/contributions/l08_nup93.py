"""Postmitotic inner scaffold completion before NUP62 recruitment.

PMID 24363447 implicates Nup53 (NUP35) binding to NDC1 in pore
assembly and regulation of membrane deformation. Assume NUP35 in the
completed NUP93 module retains access to one NDC1 binding site. An
NUP188 shortage can now accumulate anchored modules before completion.

Reactome R-HSA-9634169, PMID 20974814. POM121 links the NUP155-bearing
inner assembly to a membrane seed that already includes Nup107-160,
AHCTF1 and chromatin. Retain those partners when moving the seed into
the scaffold stock despite the abbreviated product label. Use Reactome
copy counts per pore equivalent as model inputs, not kinetic orders.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_nup62 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoreScaffoldCompletion(Component):
    source = (
        "Assume one effective completion event per seed per T at the "
        "stoichiometric supplies for one pore. Approximate independent "
        "partner availability, omitting partially occupied states. The "
        "cytosolic boundary includes NDC1 on the reforming envelope."
    )
    seed: Stock = reads_amount(U)
    ndc1: Stock = reads_amount(U)
    nup188: Stock = reads_amount(U)
    nup93: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    completion = parameter(1 / T, nonnegative=True)
    # Assume 1 T capture at the single-pore supply and 4 T residence
    # for incompletely incorporated modules. Return both upon release.
    capture = parameter(1 / (32 * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    tether = cycle(rate=capture * nup93 * ndc1,
                   per_cycle=[move(1, nup93, anchored), spend(1, ndc1)], publish_extent=True)
    detach = cycle(rate=release * anchored,
                   per_cycle=[move(1, anchored, nup93), form(1, ndc1)])
    build = cycle(
        rate=completion * seed * (anchored / (32 * U)) * (nup188 / (16 * U)),
        per_cycle=[move(1, seed, ready), spend(32, anchored), spend(16, nup188)],
        publish_extent=True,
    )


seed = cell.stock(cytosol, "ne_pom121_nup107_160_ahctf1_chromatin", U)
ndc1 = cell.stock(cytosol, "ne_ndc1", U)
nup188 = cell.stock(cytosol, "nup188", U)
nup93 = cell.stock(cytosol, "nup93_complex", U)
anchored = cell.stock(cytosol, "ndc1_nup35_nup93_module", U)
route = PoreScaffoldCompletion(anchored=anchored, seed=seed, ndc1=ndc1, nup188=nup188, nup93=nup93, ready=scaffold)
parts: tuple[Component, ...] = (route,)
# Vary NDC1 at fixed seed and other partners. Count 32 per completed
# scaffold including those subsequently converted to central channels.
start: dict[Stock, Quantity] = {s: 0 * U for s in (seed, ndc1, nup188, nup93, anchored)}
