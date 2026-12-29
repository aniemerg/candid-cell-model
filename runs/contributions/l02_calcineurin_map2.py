"""OPR-P63098-P11137. The calcineurin holoenzyme takes the MARK
phosphate off MAP2c, so MAP2c returns to the microtubule.

PMID 2987415 (Goto et al. 1985, J Neurochem; brain enzyme and
purified substrates) is the step behind the signed edge:
calcineurin dephosphorylates microtubule-associated protein 2, tau
factor and tubulin. The cell already uses that record for the tau
arm in l12b_tau_calcineurin_sites; this is its MAP2 arm. PMID
8393539 reports NMDA-stimulated MAP2 dephosphorylation in brain
slices, a context with no counterpart here and not modelled.

PPP3R1 is the regulatory B subunit inside the holoenzyme, not an
actor on its own, so the enzyme here is the mobile
PPP3R1-calmodulin holoenzyme that l01_tau_calcineurin owns with its
calcium loading, and the reset is its step unchanged: one phosphate
to the shared cytosolic pool per mark, the enzyme retained.

The substrate is the MARK-phosphorylated MAP2c of l01_map2c, the
form that cannot hold a microtubule dimer. Removing the mark returns
it to the free pool, which protects a dimer again, so fewer bare
dimers are left for KIF5C delivery, the comparison that module sets
up. That is what changes downstream.

Assumed: equal activity on this substrate and on tau, since the
record reports dephosphorylation of both without a rate comparison
mapped here, and no site preference, which it also found for tau.
Tubulin, the record's third substrate, has no phosphorylated state in
this cell and is left alone: unknown, not zero. Both the holoenzyme
and MAP2c are conditional cohorts, so nothing happens without them.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_map2c import free, modified
from runs.contributions.l01_tau_calcineurin import TauRecovery, mobile, phosphate_c


class MapTwoRecovery(TauRecovery):
    source = (
        "PMID 2987415 calcineurin dephosphorylation of MAP2. Reuse the "
        "l01_tau_calcineurin step unchanged: the same mobile holoenzyme, "
        "its 1/(U T) activity borrowed from the l02_akap5 reporter rate "
        "at low occupancy, one phosphate released per mark, the enzyme "
        "retained. Equal activity with tau is assumed."
    )


# No stock is declared here and no policy added: the phosphorylated
# form is owned by l01_map2c, which had no consumer for it, the free
# pool and the holoenzyme keep their own policies, and the phosphate
# goes to the shared cytosolic pool.
parts: tuple[Component, ...] = (
    MapTwoRecovery(enzyme=mobile, substrate=modified, free=free,
                   pi=phosphate_c).named("l02_map2c_mark_reset"),
)
start: dict[Stock, Quantity] = {}
