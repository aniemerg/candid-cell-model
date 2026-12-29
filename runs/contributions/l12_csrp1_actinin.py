"""CSRP1 holds the actin-binding domain of adhesion alpha-actinin.

P21291 (UniProtKB 2026_04) CSRP1 / CRP1: GO:0042805 enables actinin binding
(IBA, no experimental reference in the entry); GO:0005925 located_in focal
adhesion (HDA, PMID:21423176); nucleus; function lead "could play a role in
neuronal development". The actinin assertion in the entry is inferred from
a biological ancestor, so it is not on its own support for the pair, and
the primary record is used instead: Pomies, Louis and Beckerle, J Cell Biol
1997; 139(1):157-168, PMID:9314536, doi:10.1083/jcb.139.1.157. That paper
maps the contact at both ends. On alpha-actinin, CRP1 binds the 27-kD
actin-binding domain. On CRP1, the alpha-actinin-binding region is LIM1,
the N-terminal 107 residues, and the LIM2 fragment does not associate with
the cytoskeleton in living cells. CRP1 and alpha-actinin colocalize along
actin stress fibers, and the N-terminal region is sufficient to target CRP1
to the actin cytoskeleton.

Which site is limiting, and why it matters here. The site is the
alpha-actinin actin-binding domain, and the cell already spends it: in
runs.contributions.l01_parvb_actinin the adhesion alpha-actinin dimer is
docked by assembled beta-IPP and then used by AdhesionBridges to mask two
ACTB equivalents as a crosslink. A dimer whose actin-binding domain is held
by CSRP1 is withheld from both steps, which is the mechanistic reading of
the 1997 map rather than a steric guess: the occupied surface is the one
the crosslink needs. So recruitment lowers `cpx10314_actinin` and
`cpx10314_actinin_actb_pair`, release restores them, and the filament
cohort of runs.contributions.destinations keeps the subunits a crosslink
would have masked.

Material and context. Every partner returns whole on release; CSRP1 is
counted across free and held, and the dimer across free, held here, IPP
anchored and crosslinked. The effect is conditional on the adhesion cohort
being supplied: with no adhesion alpha-actinin dimers, which is the default
state of that module, there is nothing to hold. Only the focal-adhesion
cohort is modeled. The entry also places CSRP1 in the nucleus and the
function lead points at neuronal development; neither has a partner in this
record, and leaving them out records them as unknown rather than as zero.

Units and provenance. Measured: the contact and the two mapped regions
(PMID:9314536); the focal adhesion location (HDA, PMID:21423176); the
primary human hepatocyte total of 3.18e5 CSRP1 copies per cell (Niu et al.,
PMID:35579278, EV2 Tab3 row 3767, estimated median of 3). That total is
recorded and not converted: U in this cell is a reference-cohort unit with
no fixed copy conversion, the hepatocyte measurement covers whole cells
rather than the adhesion-local and nuclear fractions separately, and
ploidy and active fraction are unresolved, so the free cohort is set at the
same 1 U reference the other adhesion cohorts use and the copy number
serves only to show that CSRP1 is not scarce relative to the adhesion
dimers it would hold. Borrowed: the 1/(U T) association and 0.25/T release
of NTerminusOccupancy, which are the same values l01_parvb_actinin uses for
the dimer's other contact, so a revision to either reaches both. Assumed:
one CSRP1 per dimer, the limiting case; an antiparallel dimer presents an
actin-binding domain at each rod end (PMID:10481917, as that module notes),
so a second CSRP1 per dimer is the first thing to revise. Also assumed: the
effective supply and loss below, since CSRP1 has no transcript in this cell
and no half-life is available for it.

Illustrative comparison, not a prediction. With the adhesion dimer cohort
and assembled beta-IPP supplied, raise CSRP1 supply from zero and compare
held dimers, cpx10314_actinin, the crosslinked pairs and the free filament
subunits. Implemented and parse-checked only; not imported, compiled or
exercised in any run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_parvb_actinin import dimer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12b_tmod1_tpm3 import NTerminusOccupancy
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lim1Occupancy(NTerminusOccupancy):
    source = (
        "PMID:9314536 gives the pair and both mapped regions, the 27-kD "
        "actin-binding domain of alpha-actinin and LIM1 of CRP1, with no "
        "rate, affinity or ratio. Keep the 1/(U T) association and 0.25/T "
        "release inherited from the TMOD1 tropomyosin contact, which are "
        "also what l01_parvb_actinin uses for this dimer's IPP contact, so "
        "the split follows the amounts. The held state is a dead end on "
        "purpose: the occupied surface is the dimer's actin-binding "
        "domain, so a held dimer neither docks on beta-IPP nor crosslinks "
        "filaments, and both partners return whole on release."
    )


free = cell.stock(cytosol, "csrp1_free", U)
held = cell.stock(cytosol, "csrp1_adhesion_actinin_dimer", U)
# Owned here: the free CSRP1 cohort, its one supply, its one loss and its
# one access policy, which it needs because the contact and the loss both
# spend it. The dimer keeps its declaration and starting amount in
# l01_parvb_actinin, where this change adds the one policy it now needs
# because two components spend it. Supply starts at zero so the default run
# is unchanged; the loss is the 4 T lifetime this cell uses as its nominal
# protein lifetime, assumed, not measured.
parts: tuple[Component, ...] = (
    Lim1Occupancy(cap=free, dimer=dimer, held=held).named("l12_csrp1_actinin_abd"),
    Access(pool=free).named("l12_csrp1_access"),
    synthesis(free, 0 * U / T, source="Optional adhesion CSRP1 supply, raised by the comparison."),
    degradation(free, 0.25 / T, source="Assumed first-order loss. The 4 T lifetime is not measured."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
