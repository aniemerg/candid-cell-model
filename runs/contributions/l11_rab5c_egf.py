"""Rab5C-primed patches carry the liganded EGF:EGFR dimer off the surface.

What moves: the 2:2 EGF:EGFR dimer declared by l09_egf leaves the cell
surface and appears in a Rab5C-positive early-endosome cargo pool, then is
handed on with endosome maturation. Nothing is created or destroyed: one
internalized unit still holds the same two EGFR chains and two EGF
molecules, counted once in the endosomal state, and the handoff is a move.

Which local activity loses its supply: l09_egf `expose` consumes the same
surface dimer to make the pY1045-marked receptor that l12_spry2 and its Cbl
capture read. Draining the dimer into the endosome lowers that surface
branch, so uptake and surface signalling now compete for one cargo pool
(l09_egf owns the dimer, its starting amount and its `dimerized_egfr_access`
policy; this module only spends it).

Which activity gains it: the early-endosome cargo pool, conditional on the
Rab5C route actually priming patches, and then on the Rab7a switch of
l08_mcc being flipped.

Carrier accounting: the coated patch itself belongs to l11_rab5c, whose
`fuse` already spends the primed patch into the l08_mcc Rab5-positive
endosome pool and resets the switch. This module reads that primed patch as
carrier availability and does not spend it, so no second fate, policy or
parallel vesicle route is introduced for the same object. The cost is that
cargo entry is not debited against vesicle number; when the vesicle route
and its cargo are unified, that debit belongs in l11_rab5c.

Evidence, units and context (U is the model's unit amount, T its unit time):
  * RAB5C P51148 and EGF P01133, UniProtKB 2026_04 Function, with PMID
    16086013 and PMID 17562788 cited there for Rab5C in EGF-stimulated
    endocytosis. Read as the entry's primary evidence for the DIRECTION
    (occupied receptor from surface to Rab5-positive endosome) and for
    isoform involvement, not for any rate used here.
  * Isoform choice is deliberate: this uses the Rab5C-GTP primed patch of
    l11_rab5c, not its parallel Rab5B pool. RAB5C is the abundant isoform in
    this tissue, 2.09e+06 copies/cell in primary human hepatocytes (MEASURED
    total, PMID 35579278, Niu et al. EV2 Tab3 row 4552); that is a whole-cell
    total and ploidy, the GTP-loaded fraction and the patch-localized
    fraction are unknown, not zero. No RAB5C stock, supply or loss is
    declared here; those stay with l11_rab5c. The hepatocyte RAB5C
    half-lives of 47.285 and 46.086 h (MEASURED, PMID 29449567, Mathieson
    et al. Data 2 row 3829) are recorded for that owner and are NOT
    converted into T, which has no mapping to hours in this cell.
  * Ligand dependence is the measured part of the rate's form: occupied
    EGFR is internalized about tenfold faster than unoccupied receptor
    (MEASURED, Lund, Opresko, Starbuck, Walsh and Wiley, J Biol Chem 1990,
    quantitative endocytosis analysis in human fibroblasts expressing EGFR,
    37 C: ke near 0.2/min occupied against near 0.02/min unoccupied). This
    module therefore takes only the liganded dimer and leaves the
    unliganded surface receptor of l09_egf alone. The absolute minute-scale
    constant is NOT equated with T; the magnitude below is BORROWED.
  * BORROWED rates: 1/(U^2 T) encounter scale for the patch-cargo step and
    0.5/T completion for the maturation handoff, both from the l11_rab5c
    Rab5 delivery component acting on the same objects. The 1 U switch half
    point is ASSUMED rapid equilibrium, as in l11_relch.
  * The fate beyond the maturing endosome, ESCRT sorting to degradation
    against recycling to the surface, is unresolved here, so no loss is
    assigned to the late pool. Unknown, not zero: the pool is a terminus in
    this module and the obvious next step for whoever owns that sorting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mcc import gtp as rab7_gtp
from runs.contributions.l09_egf import pair
from runs.contributions.l11_rab5c import primed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigandDrivenEntry(Component):
    """Liganded EGFR dimers leave the surface at Rab5C-primed patches.

    Rate rises with both the cargo and the available primed patch; the patch
    is retained, since l11_rab5c tracks its fusion. Unliganded surface EGFR
    is not a substrate, which is the measured ligand dependence.
    """
    source = __doc__
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(1 / (U * U * T), nonnegative=True)
    internalize = cycle(rate=uptake * cargo * carrier,
                        per_cycle=[spend(1, cargo), form(1, internal)], publish_extent=True)


class MaturationHandoff(Component):
    """Cargo follows the endosome when the Rab7a switch of l08_mcc is on.

    A move, so the two receptor chains and two ligands are preserved. With
    the switch empty the handoff stops and cargo stays in the early pool,
    which keeps the step conditional on the maturation state rather than on
    time alone.
    """
    source = __doc__
    internal: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    handoff = parameter(0.5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    advance = cycle(rate=handoff * internal * switch / (half + switch),
                    per_cycle=[move(1, internal, late)], publish_extent=True)


internal = cell.stock(cytosol, "early_endosome_egf_egfr_dimer", U)
late = cell.stock(cytosol, "maturing_endosome_egf_egfr_dimer", U)
parts: tuple[Component, ...] = (
    LigandDrivenEntry(cargo=pair, carrier=primed, internal=internal).named("l11_rab5c_egf_entry"),
    MaturationHandoff(internal=internal, late=late, switch=rab7_gtp).named("l11_rab5c_egf_handoff"),
)
# Both cargo pools start empty: everything in them arrives from the l09_egf
# surface dimer, so the internalized total can be compared against it.
start: dict[Stock, Quantity] = {internal: 0 * U, late: 0 * U}
