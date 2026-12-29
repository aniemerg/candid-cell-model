"""GLRB (P48167) anchors the glycine receptor on submembrane
gephyrin (Q9NQX3).

PMID 12684523 (Rees 2003, yeast two-hybrid and cell expression):
the intracellular loop of the receptor beta subunit binds gephyrin,
binding needs the intact C-terminal MoeA-homology domain, and
gephyrin with collybistin clusters receptors under the membrane.
PMID 26613940 (Dejanovic 2015): the gephyrin G375D variant has
lower affinity for glycine and GABA-A receptors, is not at
synapses, and also loses molybdenum cofactor synthesis.
PMID 11929858 concerns beta subunit variants and agonist
sensitivity, not gephyrin. No affinity or rate is taken.

Consequence. The alpha2-beta pentamer of l08_glrb carries one beta
subunit, so one gephyrin site. It reversibly docks on the
collybistin-held submembrane gephyrin of l08_arhgef9. A docked
receptor still conducts chloride by the same gating rule and is
outside the loss of diffuse surface receptor that this module adds.
Other routes changed: a cluster unit holding a receptor cannot
release its collybistin or its gephyrin, so less open collybistin
is left for CDC42 exchange and less soluble gephyrin for
molybdopterin adenylation and molybdenum insertion. Compare surface
receptor, chloride transfer, CDC42-GTP and cofactor output at
matched receptor delivery as gephyrin and collybistin vary.

Assumed: one cluster unit per pentamer, a 5 T anchored residence, a
20 T lifetime of diffuse surface receptor (the owner had none), and
unchanged conductance when anchored. Whether clustered gephyrin
still makes cofactor is unknown, as stated in l08_arhgef9.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_arhgef9 import held as cluster
from runs.contributions.l08_glrb import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class GephyrinAnchoring(Component):
    source = (
        "PMID 12684523. Assumed 1/(U T) docking and 0.2/T release. "
        "Gating and permeability repeat l08_glrb: Hill slope two, "
        "1 U glycine midpoint, 1/(U T) permeability, equal volumes "
        "and zero voltage. Glycine is read and not held."
    )
    receptor: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    docking = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _open = ligand * ligand / (half * half + ligand * ligand)
    anchor = cycle(rate=docking * receptor * cluster,
                   per_cycle=[spend(1, receptor), spend(1, cluster), form(1, anchored)],
                   publish_extent=True)
    release = cycle(rate=off * anchored,
                    per_cycle=[spend(1, anchored), form(1, receptor), form(1, cluster)])
    enter = flow(source=outside, target=inside, rate=permeability * anchored * _open * outside,
                 publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * anchored * _open * inside,
                 publish_total=True)


anchored = cell.stock(cytosol, "anchored_glra2_glrb_arhgef9_gephyrin", U)
parts: tuple[Component, ...] = (
    GephyrinAnchoring(receptor=surface, cluster=cluster, anchored=anchored, ligand=glycine,
                      inside=chloride_in, outside=chloride_out).named("l02b_glrb_gephyrin_anchoring"),
    degradation(surface, 0.05 / T, source="Assumed 20 T lifetime of diffuse surface receptor."),
)
# Anchored counts one pentamer (four alpha2, one beta), one gephyrin
# and one collybistin. Surface receptor total: diffuse + anchored.
start: dict[Stock, Quantity] = {anchored: 0 * U}
