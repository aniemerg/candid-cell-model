"""The smooth actomyosin ATPase cycle, with the actin it runs on accounted.

What was missing. This cell already had the smooth myosin dimer and its
regulatory light chain phospho-states (l03_mylk, l02_mypt1, l01_limch1,
l12_mylk_myh11) and, since l12_cnn1_coat, a calponin-1 coat on part of the
shared ACTB filament cohort. No module owned the cycle those states exist
to switch on. l03_mylk's `SmoothMotor` stood in for it with a note that
said what it absorbed - "Buffer actin and water" - so phospho-RLC dimers
burned ATP without ever touching a filament, and the coat on that filament
could not be felt. This module takes over that process: it attaches the
phospho-RLC dimer to shared filament subunits, hydrolyses one ATP per
detachment, and gives every subunit back. `SmoothMotor` is retired from
l03_mylk's `parts` in the same change, so the hydrolysis has one owner.

What changes over time, and what another component sees. Three things
move: the free phospho-RLC dimer cohort `smooth_myosin_one_p_rlc` owned by
l03_mylk, a new attached cross-bridge state owned here, and the shared
ACTB filament cohort of runs.contributions.destinations. An attached head
withholds its filament subunit for as long as it stays attached, so the
tropomodulin pointed-end caps (l01_tmod2, l12_tmod1, l01_tmod3,
l12_tmod4), the SYN1 bundles (l01_syn1), the beta-IPP/actinin crosslinks
(l01_parvb_actinin) and the calponin coat (l12_cnn1_coat) all see fewer
free subunits while the cycle runs, and the cycle in turn runs slower when
they have taken subunits first. Calponin's documented inhibition of this
MgATPase therefore appears here only as competition for the polymer, not
as a scaling of this rate; the direct inhibition, and its relief by
phosphorylation of calponin's actin-binding region, are still not coded
and are still missing rather than zero. The ATP debit is not the point on
its own - the detachment step is what returns the subunit - but it is a
real debit against the shared cytosolic ATP of l10_exchange, with ADP
there and inorganic phosphate in l10_nak's pool.

Units and provenance.

Measured, in vitro, borrowed across species and not converted: the
actin-activated Mg-ATPase of phosphorylated smooth muscle myosin runs at
roughly 1 s^-1 per head at saturating actin, against order 0.01 s^-1
unphosphorylated - a ~100-fold phosphorylation switch (Sellers,
Eisenberg and Adelstein, J Biol Chem 1982; Sellers, J Biol Chem 1985;
chicken gizzard heavy meromyosin, ~25 degC, low ionic strength). Smooth
muscle myosin also has a high duty ratio, near 0.2-0.5, because ADP
release limits the cycle (Cremo and Geeves, Biochemistry 1998), which is
why the attached state is modelled as long-lived rather than transient.
These are avian smooth muscle proteins measured in solution, not human
MYH11 in a cell, so they fix the shape of the cycle - a slow, rate-setting
detachment and a strong dependence on light chain phosphorylation - and
not the numbers.

Assumed, and replaceable: this cell has no seconds-per-T or
copies-per-U conversion, so the ATPase step is written at 1/T per attached
head at saturating ATP, the same unit-input hazard scale l03_mylk used for
the kinase gate, and attachment borrows the 1/(U T) encounter coefficient
that every other protein binding this same polymer uses, so a revision
there reaches this contact too. One filament subunit per attached dimer is
the lower bound: only one head of the dimer need attach in the activated
state, and the record here does not resolve two-headed binding. The ATP
half-saturation is set to the 1 U reference of this cell; the measured Km
of actomyosin for MgATP is tens of micromolar against millimolar cellular
ATP, so in a converted cell this term would sit near saturation and could
be dropped.

Not coded here: force, shortening, the attached-state substeps (ATP
binding, hydrolysis, phosphate release, ADP release) that the duty-ratio
reference resolves, and the unphosphorylated cycle, whose measured rate is
two orders of magnitude lower and which the gate below sets to zero rather
than to a small number. Only the phospho-RLC dimer enters.

Illustrative comparison, not a prediction. With the filament cohort
supplied, drive calcium through l03_mylk's kinase and compare attached
cross-bridges, free filament subunits, calponin-coated subunits and the
ATP debit with and without the kinase, and again with CNN1 raised from
zero. Implemented and parse-checked only: not imported, compiled or
exercised in any run.

PMIDs for the references above were not looked up in this offline run; the
author, year, journal and preparation are given instead so each can be
resolved and replaced.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l03_mylk import active as phospho_dimer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SmoothCrossBridge(Component):
    source = (
        "Phosphorylated smooth muscle myosin turns its actin-activated "
        "Mg-ATPase ~100-fold faster than the unphosphorylated protein "
        "(Sellers, Eisenberg and Adelstein, JBC 1982; Sellers, JBC 1985; "
        "gizzard HMM in solution), and ADP release limits the cycle, "
        "giving a high duty ratio (Cremo and Geeves, Biochemistry 1998). "
        "Coded: only the phospho-RLC dimer attaches; attachment withholds "
        "one shared ACTB subunit; one ATP is spent per detachment and the "
        "subunit returns whole. The attached state stands for every "
        "nucleotide substep those references resolve, so its single 1/T "
        "hazard absorbs ATP binding, hydrolysis, phosphate release and the "
        "rate-setting ADP release together."
    )
    heads: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    attachment = parameter(1 / (U * T), nonnegative=True)
    detachment = parameter(1 / T, nonnegative=True)
    # Bounded away from zero so the saturating term below can never divide
    # by an empty pool, whatever a run overrides it to.
    half_atp = parameter(1 * U, nonnegative=True, within=(0.01, 100))
    # One phospho-RLC dimer takes one shared filament subunit out of reach
    # and is retained in the attached state.
    bind = cycle(
        rate=attachment * heads * actin,
        per_cycle=[move(1, heads, attached), spend(1, actin)],
        publish_extent=True,
    )
    # The ATPase step: detachment costs one ATP, releases ADP and
    # phosphate, and gives the subunit back. The denominator cannot vanish.
    turn_over = cycle(
        rate=detachment * attached * atp / (atp + half_atp),
        per_cycle=[move(1, attached, heads), move(1, atp, adp),
                   form(1, phosphate), form(1, actin)],
        publish_extent=True,
    )


# Owned here: the attached state only. The phospho-RLC dimer keeps its
# declaration, starting amount and any policy in l03_mylk, the filament
# cohort keeps its own in runs.contributions.destinations, and the
# nucleotide pools keep theirs in l10_exchange and l10_nak.
attached = cell.stock(cytosol, "myh11_actb_attached_head", U)
parts: tuple[Component, ...] = (
    SmoothCrossBridge(heads=phospho_dimer, actin=filament, attached=attached,
                      atp=atp_c, adp=adp_c,
                      phosphate=phosphate_c).named("l12_myh11_crossbridge"),
)
# Count one myosin dimer across free and attached, and one ACTB subunit per
# attached head alongside the caps, bundles, crosslinks and calponin coats
# on the same cohort. ATP spent equals phosphate formed equals detachments.
start: dict[Stock, Quantity] = {attached: 0 * U}
