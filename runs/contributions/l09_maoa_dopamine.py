"""MAOA deaminates cytosolic dopamine, which COMT and VMAT1 also compete for.

R-HSA-379382 (Reactome release 99, Enzymatic degradation of dopamine by
monoamine oxidase): MAOA with its FAD deaminates dopamine to DOPAC, citing
PMID 6408492. Reactome lumps the aldehyde intermediate: the amine oxidase
gives 3,4-dihydroxyphenylacetaldehyde and an aldehyde dehydrogenase makes
the acid.

l10_maoa already cycles the outer-membrane MAOA between its FAD and FADH2
states on serotonin, spending oxygen and leaving peroxide in the cytosolic
pool that PRDX1 clears, and l07_comt methylates the cytosolic dopamine of
l11_vmat1 before storage. The amine oxidase branch of that same dopamine was
missing. Add it with the same two half reactions and the same enzyme states,
so the two branches of MAOA compete for one holoenzyme and the two routes of
dopamine compete for the amine.

So a dopamine pulse now splits between storage, methylation and oxidation,
each oxidation costs one oxygen and leaves one peroxide for the shared sink,
and the ammonium pool of l12_upb1 gains the released nitrogen.

The aldehyde dehydrogenase step is lumped into this one event, as Reactome
does, so no aldehyde intermediate is counted and the NAD it would spend is
not debited: that is a gap, not a claim. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_csad import oxygen
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l10_maoa import MonoamineTurnover, reduced, resting
from runs.contributions.l11_vmat1 import cargo
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DopamineTurnover(MonoamineTurnover):
    source = (
        "R-HSA-379382 and PMID 6408492 for the reaction. Reuse the l10_maoa "
        "half reactions and their assumed scales, 1/(U T) oxidation and "
        "2/(U T) reoxidation, with no relative preference between serotonin "
        "and dopamine taken from the entry: the two branches share one "
        "holoenzyme and its allocation policy. The acid is formed directly, "
        "since Reactome lumps the aldehyde dehydrogenase step."
    )


acid = cell.stock(cytosol, "dopac", U)
# MAOA in both flavin states, oxygen, the peroxide sink, the ammonium pool
# and the cytosolic dopamine all keep their declarations, starting amounts
# and policies with their owners.
parts: tuple[Component, ...] = (
    DopamineTurnover(resting=resting, reduced=reduced, amine=cargo, aldehyde=acid,
                     nitrogen=ammonium, oxygen=oxygen,
                     peroxide=peroxide).named("l09_maoa_dopamine_turnover"),
)
# One dopamine per acid, with its nitrogen in the ammonium pool and one
# peroxide per reoxidation of the flavin.
start: dict[Stock, Quantity] = {acid: 0 * U}
