"""MAOA finishes the COMT branch of dopamine turnover at homovanillate.

R-HSA-379395 (Reactome release 99, Enzymatic degradation of dopamine by
COMT): MAOA with its FAD deaminates 3-methoxytyramine to homovanillate,
citing PMID 8515683 and PMID 4398930. As in the other MAOA events, Reactome
lumps the aldehyde intermediate and the dehydrogenase that oxidizes it.

l07_comt methylates cytosolic dopamine into a 3-methoxytyramine pool that
nothing consumed, and l10_maoa holds the holoenzyme that l09_maoa_dopamine
also uses for dopamine itself. Give the methylated amine its fate with the
same two half reactions, so the three branches of MAOA share one enzyme and
both routes out of dopamine, methylation first or oxidation first, end at
the same homovanillate.

So the COMT product no longer accumulates, the oxidation costs one more
oxygen and leaves one more peroxide for the shared sink of l05_catalase, and
the ammonium pool of l12_upb1 gains the nitrogen. The dopamine pulse is
absent by default, so nothing moves until it is supplied.

The aldehyde dehydrogenase step is lumped here, as Reactome does, so no
intermediate is counted and the NAD it would spend is not debited. The acid
is the same metabolite that COMT would make from the DOPAC of
l09_maoa_dopamine; that other route into it is not built here, so this pool
counts only what passes through 3-methoxytyramine. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_csad import oxygen
from runs.contributions.l05_catalase import cytosolic as peroxide
from runs.contributions.l07_comt import product as methoxytyramine
from runs.contributions.l10_maoa import MonoamineTurnover, reduced, resting
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MethoxyamineTurnover(MonoamineTurnover):
    source = (
        "R-HSA-379395 with PMIDs 8515683 and 4398930 for the reaction. Reuse "
        "the l10_maoa half reactions and their assumed 1/(U T) oxidation and "
        "2/(U T) reoxidation, with no relative preference among the three "
        "amines taken from the entries, so they differ only in abundance. "
        "The acid is formed directly, since the dehydrogenase is lumped."
    )


acid = cell.stock(cytosol, "homovanillate", U)
# MAOA in both flavin states, oxygen, the peroxide sink, the ammonium pool
# and the 3-methoxytyramine all keep their declarations, starting amounts
# and policies with their owners.
parts: tuple[Component, ...] = (
    MethoxyamineTurnover(resting=resting, reduced=reduced, amine=methoxytyramine, aldehyde=acid,
                         nitrogen=ammonium, oxygen=oxygen,
                         peroxide=peroxide).named("l09_maoa_3mt_turnover"),
)
# One methylated amine per acid, with its nitrogen in the ammonium pool and
# one peroxide per reoxidation of the flavin.
start: dict[Stock, Quantity] = {acid: 0 * U}
