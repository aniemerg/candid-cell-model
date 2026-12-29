"""R-HSA-9858800. TRPV4 (Q9HBA0) with calmodulin carries bath
calcium into the cytosol of a flow-stimulated endothelial cell.

No TRPV4 existed. PMID 33298523 (endothelial cells under fluid
shear): PIEZO1 starts the calcium rise and opens TRPV4 through
phospholipase A2, and the sustained rise at high or long shear
needs TRPV4. PMID 12879072 (vascular endothelial cells):
arachidonic acid opens TRPV4 only after a P450 epoxygenase makes
5,6-EET, active below 1 micromolar. PMID 12724311 and 20485495:
calcium that has entered binds calmodulin at a C-terminal site,
which displaces an autoinhibitory N-terminal contact and speeds
and enlarges the current, and potentiation is often followed by
inhibition. PMID 31722978: TRP channels do not sense membrane
stretch themselves, so no force term is given to TRPV4.

The existing chain supplies the trigger. Open PIEZO1 of l11_piezo1
raises exchangeable calcium, which recruits cPLA2alpha in
l11_pla2g4a and l10_cpla2_pi, which frees arachidonate. TRPV4
reads that free arachidonate as its lipid gate. No epoxygenase or
EET stock exists, so the gate midpoint absorbs the conversion to
5,6-EET. With no free arachidonate nothing passes.

A resting tetramer passes calcium weakly. With cytosolic calcium
it takes one calmodulin carrying four calcium ions and conducts
five times better, the event's TRPV4:CALM1:Ca2+ form, so entry
feeds on itself. High cytosolic calcium then desensitizes the
loaded channel, which recovers slowly and gives calmodulin and
calcium back. Source and destination: each ion leaves the shared
external calcium and joins exchangeable cytosolic calcium, where
PMCA, cPLA2 recruitment and calmodulin targets use it. Calmodulin
held on the channel is unavailable to TRPV5, TRPV6 and its other
partners.

At equal open PIEZO1 and arachidonoyl-PC vary TRPV4 and compare
the late calcium rise and bath loss. Counts: channel is resting +
loaded + desensitized. The last two each hold one calmodulin and
four calcium ions. Bath plus cytosolic plus held calcium is kept.

Measured: the order PIEZO1, PLA2, TRPV4, the need for the
calmodulin site and for epoxygenase. No fold, rate or affinity was
reported. Borrowed: calmodulin loading 1/(U^2 T) and release 0.5/T
and the 1/(U T) permissive flux scale from l08_trpv5. Assumed: 0.2
of that flux at rest, 0.5 U lipid midpoint, desensitization up to
0.5/T at a 1 U calcium midpoint and 0.1/T recovery. Sodium passage
through this nonselective channel and voltage are not modeled.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l02_msra import repaired
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alox12 import acid as arachidonate
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ShearLipidChannel(Component):
    source = (
        "Q9HBA0 RHEA:29671. PMID 12724311 and 20485495 for calmodulin "
        "potentiation and later inhibition, PMID 12879072 for the "
        "arachidonate-derived gate. Lipid is read and not consumed. "
        "One calmodulin and four calcium per loaded tetramer as in "
        "l08_trpv5. Flux, midpoint and desensitization values are "
        "assumed. Bath, calcium and calmodulin policies stay with "
        "their owners."
    )
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    cam: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    basal = parameter(0.2 / (U * T), nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    closure = parameter(0.5 / T, nonnegative=True)
    recovery = parameter(0.1 / T, nonnegative=True)
    # half stays positive, so the divisors are never zero.
    _gate = lipid / (half + lipid)
    potentiate = cycle(rate=association * resting * inside * cam,
                       per_cycle=[move(1, resting, loaded), spend(4, inside), spend(1, cam)])
    relax = cycle(rate=release * loaded,
                  per_cycle=[move(1, loaded, resting), form(4, inside), form(1, cam)])
    desensitize = flow(source=loaded, target=spent,
                       rate=closure * loaded * inside / (1 * U + inside))
    recover = cycle(rate=recovery * spent,
                    per_cycle=[move(1, spent, resting), form(4, inside), form(1, cam)])
    leak = flow(source=outside, target=inside, rate=basal * resting * outside * _gate,
                publish_total=True)
    entry = flow(source=outside, target=inside, rate=permeability * loaded * outside * _gate,
                 publish_total=True)


resting = cell.stock(cytosol, "surface_trpv4", U)
loaded = cell.stock(cytosol, "surface_trpv4_ca4_cam", U)
spent = cell.stock(cytosol, "surface_trpv4_ca4_cam_desensitized", U)
parts: tuple[Component, ...] = (
    ShearLipidChannel(resting=resting, loaded=loaded, spent=spent, lipid=arachidonate,
                      cam=repaired, outside=bath, inside=calcium).named("l08b_trpv4_calcium_entry"),
    Access(pool=resting).named("l08b_trpv4_resting_access"),
    synthesis(resting, 0 * U / T, source="Optional endothelial surface cohort, no message modeled."),
    degradation(resting, 0.1 / T, source="Assume a 10 T surface lifetime. Loaded forms protected."),
)
start: dict[Stock, Quantity] = {resting: 0 * U, loaded: 0 * U, spent: 0 * U}
