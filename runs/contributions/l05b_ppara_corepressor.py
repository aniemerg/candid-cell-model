"""R-HSA-400183. The PPARalpha:RXRalpha heterodimer binds a corepressor
complex, which takes the dimer off its target genes and takes NCOR1 away
from everything else that silences with it.

l06_ppara_rxra owns the 1:1 PPARalpha:RXRalpha pair and the policy for
everything that draws on it; l10_ppara owns free NCOR1 and uses it for
the separate, SUMO-dependent mask on the PPARalpha monomer, which is a
different Reactome event from this one. The corepressor contact on the
heterodimer itself was missing, so the pair could only ever be
productive.

Which partner is counted, and which are named only. The event lists
NCOR1 with SIN3A, SIN3B and TBL1X or TBL1XR1 as the corepressor set.
One contact is counted here, with NCOR1 as the counted subunit because
that pool already exists and is already shared; SIN3A, SIN3B and the TBL1
proteins are named as members of the same complex and are not counted,
so no separate stoichiometry is asserted for them and the hepatocyte
figures supplied for them are recorded rather than applied: TBL1XR1 at
6.6e4 copies per cell (PMID 35579278), with half-lives of 30.6 and 31.5 h
for SIN3A and 28.1 and 29.2 h for TBL1XR1 (PMID 29449567). No
hours-to-T mapping exists in this cell, and these subunits have no stock
to carry a loss, so nothing is derived from them here.

Which free partner becomes limiting, and who sees it. Both, and both are
already contested. The heterodimer is the pool every PPARalpha target
module draws on, so a pair held by the corepressor is a pair not
available to them, under the one policy l06_ppara_rxra holds. Free NCOR1
is the more heavily shared of the two: the l04b_skil_ncor_smad note
lists l07_setd5, l04_rbpj_ncor, l04_nicd1_import, l07_nr1d1, l07_thap7,
l07_runx1t1, l04_abca1_ppara and the SUMO mask in l10_ppara as drawing
on the same pool, and that pool had no allocation policy of its own
although several components spend it. One is added with its declaration
in l10_ppara as part of this change, so every one of those repression
steps now shares it under a single ceiling.

Scope, stated rather than implied. The complex is counted and given no
transcriptional effect of its own: this cell has no PPARalpha promoter
occupancy term for the dimer to be withdrawn from by name, so repression
appears only as the pair's absence from the shared pool. Ligand-dependent
corepressor release, the usual counterpart of this step, is not built
here: l08_fabp1_nuclear already releases the SUMO-dependent mask in
l10_ppara, and the ligand-dependent exchange on the heterodimer belongs
with the coactivator event (R-HSA-400204's neighbours), left to its own
author. What this module gives is the apo state and a reversible
contact, so a run can compare a dimer that is free with one that is held.

Assumed. The rates. No association rate for this contact was found, as
l06_ppara_rxra says of the pairing itself, so its borrowed nuclear
contact scale is used again here: 1/(U T) encounter and 0.5/T separation
for a 2 T complex, both replaceable. One corepressor complex per dimer.

Implemented and parse-checked only. Not exercised in a run.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ppara_rxra import paired
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import cell, nucleus


class CorepressorContact(Component):
    source = (
        "R-HSA-400183 with PMID 10529898, 18288277, 11330046 and "
        "16476485 as its references: the unliganded PPARalpha:RXRalpha "
        "heterodimer carries a corepressor complex of NCOR1 with SIN3A or "
        "SIN3B and TBL1X or TBL1XR1. Borrowed from l06_ppara_rxra, which "
        "took them from the PPARG2 pairing in l04_pparg_rxra: 1/(U T) "
        "encounter and 0.5/T separation for a 2 T complex. Assumed: one "
        "corepressor complex per dimer, NCOR1 as its counted subunit with "
        "the others named but not counted, and no requirement beyond the "
        "two partners being free. Reversible, with both returned intact, "
        "so the dimer and NCOR1 totals are each conserved across free and "
        "held states."
    )
    dimer: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    engage = cycle(
        rate=on * dimer * corepressor,
        per_cycle=[spend(1, dimer), spend(1, corepressor), form(1, held)],
        publish_extent=True,
    )
    separate = cycle(
        rate=off * held,
        per_cycle=[spend(1, held), form(1, dimer), form(1, corepressor)],
    )


# Declared and owned here: only the repressive complex. The heterodimer
# keeps its owner (l06_ppara_rxra, with the policy for everything drawing
# on it) and free NCOR1 keeps l10_ppara, whose file now carries the one
# policy for the several components that spend it.
held = cell.stock(nucleus, "ppara_rxra_ncor1_sin3", U)
parts: tuple[Component, ...] = (
    CorepressorContact(dimer=paired, corepressor=ncor, held=held,
                       ).named("l05b_ppara_rxra_corepressor"),
)
# Both inputs start at zero in their owners, so this is quiet until a run
# supplies them. With both present, compare NCOR1 zero against positive at
# a matched dimer: the PPARalpha target modules see fewer free pairs, and
# the SUMO mask in l10_ppara and the other NCOR1 complexes see less free
# corepressor, with the complex itself given no effect of its own.
start: dict[Stock, Quantity] = {held: 0 * U}
