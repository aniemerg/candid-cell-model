"""P51151 to O60664. Rab9A on TIP47 is what loads CI-MPR into a carrier.

PMID 12032303 (Hanna, Carroll and Pfeffer, Proc Natl Acad Sci USA
2002;99:7450-7454) carries the step behind this signed edge: TIP47 binds
the cytoplasmic domains of both the cation-dependent and the
cation-independent mannose 6-phosphate receptors, Rab9 also binds TIP47,
and Rab9 binding enhances TIP47 binding to the cation-independent
receptor; TIP47 residues 161-169 are essential for the Rab9 contact, and
TIP47 is required for MPR transport from endosomes to the trans-Golgi,
both in vitro and in cells. So the positive effect is on TIP47's
affinity for the receptor tail, not on TIP47 abundance. Of the two other
records on the edge, PMID 16189514 (Rual et al., Nature 2005) is a
proteome-scale two-hybrid map that establishes no context or rate, and
PMID 18195106 (Ganley et al., J Cell Biol 2008) covers Rab9, GCC185 and
the syntaxin 10 SNARE complex without TIP47; that downstream half is
already in l11_rhobtb3.

What was missing. l11_rhobtb3 carries the whole retrograde half, a
mobile carrier holding one Rab9, one TIP47 and one MPR that RhoBTB3
strips before GCC185 tethering and syntaxin 10 fusion return the
receptor to the TGN, but rab9_mpr_mobile starts at zero and has no
source: the carrier is supplied, never formed. This module forms it, out
of the free TIP47 that stripping releases, a free late-endosomal Rab9A
cohort and an available CI-MPR, which is the step the record describes.

What changes for a downstream partner of PLIN3. TIP47 taken into a
carrier is out of released_tip47, the pool l01_plin3 uses to coat
nascent droplets, so less TAG is covered and PNPLA2 keeps more access to
it; and every carrier formed enters the RhoBTB3, GCC185 and SNARE queue
of l11_rhobtb3, so MPR return to the TGN, the PHETA1 and GLUT4
comparisons there and the sorting in l11_mpr_reuse all respond to Rab9A
and CI-MPR supply.

Limited case, stated plainly. The enhancement is implemented as a
requirement: only the Rab9A-bound form of TIP47 captures the receptor
here. Bare TIP47 also binds both receptor tails in the source, but a
TIP47:MPR complex without Rab9A cannot become the Rab9-bearing carrier
this cell counts, and adding a fourth, dead-end state would buy nothing,
so the affinity difference is carried as Rab9A occupancy rather than as
two rate constants. That makes Rab9A supply the knob, which is the
measured direction, and it overstates the difference: the bare route is
unknown here, not zero. The cation-dependent receptor of l11_rin3 and
l09_m6pr keeps its own distinct route and is untouched, as the record's
enhancement is reported for the cation-independent receptor.

Values. Measured in the source: the contacts, the enhancement, the
161-169 requirement and the transport dependence. Not in it: any
affinity, rate or copy number; no Kd is reported. Borrowed: 1/(U T)
association and 2 T residence, the unit scale used for assumed partners
throughout this cell, and the same 1/(U T) for cargo capture, matching
the carrier-handling constants in l11_rhobtb3. Assumed: one Rab9A, one
TIP47 and one receptor per carrier, as l11_rhobtb3 already counts them;
free cohorts of Rab9A and CI-MPR supplied at zero by default, because
this cell otherwise carries Rab9A only as the copy retained on a
supplied carrier and has no CI-MPR pool at all, and both amounts are
unknown, not zero; and a 20 T lifetime for each free cohort. Whether
Rab9A must be GTP-loaded for the TIP47 contact is not stated in the
record, so no nucleotide step is added; the carrier's retained Rab9A
enters the existing GTP cycle of l09_rab9a once stripped.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rhobtb3 import mobile, tip47
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tip47CargoSelection(Component):
    """Rab9A occupying TIP47, and the loaded CI-MPR carrier it makes."""
    source = (
        "PMID 12032303: TIP47 binds the MPR cytoplasmic tails, Rab9 "
        "binds TIP47 and enhances its binding to the cation-independent "
        "receptor. Direction only; the paper reports no affinity or "
        "rate. Borrow 1/(U T) association, 2 T residence and 1/(U T) "
        "cargo capture, the unit scales used for the carrier handling "
        "in l11_rhobtb3. One Rab9A, one TIP47 and one receptor per "
        "carrier, as that module counts them. The capture is written "
        "only for the Rab9A-bound form, so Rab9A supply gates carrier "
        "formation; the bare-TIP47 route is left out, not set to zero "
        "by evidence."
    )
    rab9a: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=binding * rab9a * factor,
                   per_cycle=[move(1, factor, pair), spend(1, rab9a)])
    disengage = cycle(rate=off * pair,
                      per_cycle=[move(1, pair, factor), form(1, rab9a)])
    load = cycle(rate=capture * pair * cargo,
                 per_cycle=[move(1, pair, carrier), spend(1, cargo)], publish_extent=True)


rab9a = cell.stock(cytosol, "late_endosomal_rab9a", U)
pair = cell.stock(cytosol, "rab9a_tip47", U)
cargo = cell.stock(cytosol, "late_endosomal_ci_mpr", U)
parts: tuple[Component, ...] = (
    Tip47CargoSelection(rab9a=rab9a, factor=tip47, pair=pair, cargo=cargo,
                        carrier=mobile).named("l12_rab9a_tip47_loading"),
    Access(pool=rab9a).named("l12_late_rab9a_access"),
    Access(pool=pair).named("l12_rab9a_tip47_access"),
    Access(pool=cargo).named("l12_late_ci_mpr_access"),
    *(synthesis(s, 0 * U / T, source=note) for s, note in (
        (rab9a, "Optional free late-endosomal Rab9A cohort, off by default. This cell "
                "otherwise holds Rab9A only as the copy retained on a supplied carrier "
                "in l11_rhobtb3, so this is a separate cohort. Amount unknown, not zero. "
                "The hepatocyte total of 2.69e+05 copies/cell for P51151 (PMID 35579278 "
                "EV2 Tab3 row 4554) is whole-cell and sets no membrane-local U."),
        (cargo, "Optional available CI-MPR cohort, off by default. No CI-MPR pool existed "
                "in this cell; the CD-MPR sites of l11_rin3 and l09_m6pr are a distinct "
                "route and are not reused here."),
    )),
    *(degradation(s, 0.05 / T, source=(
        "Assume a 20 T free lifetime, the convention for the other unsupplied cohorts "
        "here. Material in a carrier is protected. The PLIN3 hepatocyte half-lives of "
        "65.278 and 62.462 h (PMID 29449567 Data 2 row 3471) are not converted: no "
        "hours-to-T mapping exists and TIP47 loss already belongs to its own owner."
    )) for s in (rab9a, cargo)),
)
# released_tip47 is formed by RhoBTB3 stripping in l11_rhobtb3 and spent
# by droplet coating in l01_plin3 and by this loading, so its owner now
# carries the one allocation policy for it. rab9_mpr_mobile is only
# formed here, so it gains none.
# Compare MPR return to the TGN, PLIN3-covered TAG and free TIP47 across
# late-endosomal Rab9A at fixed CI-MPR, then across CI-MPR at fixed Rab9A.
start: dict[Stock, Quantity] = {rab9a: 0 * U, pair: 0 * U, cargo: 0 * U}
