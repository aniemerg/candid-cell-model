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
from cellmodel import Component, Quantity, Stock
from runs.contributions.l10_maoa import SubstrateOxidation, reduced, resting
from runs.contributions.l11_vmat1 import cargo
from runs.contributions.l12_upb1 import ammonium
from runs.contributions.l05_dopac import acid


class DopamineTurnover(SubstrateOxidation):
    source = (
        "R-HSA-379382 and PMID 6408492 for the reaction. Reuse the l10_maoa "
        "half reactions and their assumed scales, 1/(U T) oxidation and "
        "2/(U T) reoxidation, with no relative preference between serotonin "
        "and dopamine taken from the entry: the two branches share one "
        "holoenzyme and its allocation policy. The acid is formed directly, "
        "since Reactome lumps the aldehyde dehydrogenase step."
    )


# Alternative to the DOPAL-producing route in l05_dopac, with ALDH
# lumped into the first event. Keep it available for substitution, but
# install only the resolved reaction, which also accounts for NAD.
lumped = DopamineTurnover(
    resting=resting, reduced=reduced, amine=cargo, aldehyde=acid, nitrogen=ammonium,
).named("l09_maoa_dopamine_turnover")
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
