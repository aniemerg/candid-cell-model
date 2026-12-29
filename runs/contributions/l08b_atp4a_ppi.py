"""Apical ATP4A:ATP4B sequesters surface polyphosphoinositide.

Reactome R-HSA-9727188 "ATP4A:ATP4B binds PPIs" (human release 99, under
R-HSA-936837 Ion transport by P-type ATPases) gives the participants and the
direction used here: the assembled gastric pump heterodimer (ATP4A P20648,
ATP4B P51164) and a polyphosphoinositide form a lipid-bound pump. The event
is cited for the binding itself and its participants only; its references
(PMID 27067231, PMID 16700898, PMID 6832622) were not read for this code, so
no affinity, residue, stoichiometry beyond one lipid per heterodimer, or
functional consequence is taken from them. Treat the lipid identity as
PI(4,5)P2, the one polyphosphoinositide the cell already tracks at the
surface (l05_bdkrb2 `surface_pi45p2`); PI4P and PI(3,4,5)P3 are left out
rather than set to zero, and the event's "PPIs" is broader than this leg.

What changes and what another component sees. Binding draws on two pools at
once, so both free partners fall together: the free apical pump cohort in
l08_atp4a (`apical_atp4a_atp4b`), which drives the existing H/K exchange
there, and free surface PI(4,5)P2, which PLC-beta cleaves to 1,2-DAG and
Ins(1,4,5)P3 in l05_bdkrb2 and which SESTD1 and the other surface binders
also take. Sequestering lipid into pump complexes therefore lowers the DAG
and IP3 a bradykinin pulse produces at the same PI(4,5)P2 supply. Release
returns both partners intact, so no lipid is destroyed by this route; pump
retirement stays with the single degradation owner in l08_atp4a, acting on
the free surface pool only, so a retired pump never carries lipid away.

Assumed, not measured: no activity difference between the free and the
lipid-bound heterodimer. The event is a binding step, and the cited record
does not resolve what the bound lipid does to turnover, so the bound cohort
carries the same ApicalPotassiumPump cycle at the same per-pump turnover as
the free cohort in l08_atp4a. Total secretion is thus unchanged by binding
and the modeled consequence is lipid sequestration alone. A supported
PPI-dependence of pump activity would replace the shared `maximum` here with
a separate parameter and is the obvious next step.

Borrowed rates: association 1/(U*T) and dissociation 0.5/T, taken from the
surface PI(4,5)P2 docking scale already used for SESTD1 in l09_sestd1, so
occupancy is comparable between the two surface binders. These are internal
model scales, not measured on-rates. Like the rest of l08_atp4a this route
is quiescent unless the gastric tubulovesicular reserve is supplied, since
`apical_atp4a_atp4b` starts empty; it is a conditional gastric cohort, not a
feature of every human cell.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_atp12a import (
    ApicalPotassiumPump, adp_c, atp_c, h_in, phosphate_c, potassium_in,
)
from runs.contributions.l08_atp4a import h_out, potassium_out, surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PumpLipidBinding(Component):
    source = (
        "R-HSA-9727188 participants and direction. One polyphosphoinositide "
        "per assembled ATP4A:ATP4B heterodimer; the record gives no higher "
        "lipid stoichiometry, so one is used rather than assumed cooperative "
        "occupancy. Reversible, with both partners returned on release. "
        "Borrow 1/(U*T) association and 0.5/T dissociation from the surface "
        "PI(4,5)P2 docking scale of l09_sestd1 (SESTD1), giving half the "
        "pump cohort lipid-bound near 0.5 U free lipid. Assumed scales."
    )
    pump: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=association * pump * lipid,
        per_cycle=[spend(1, pump), spend(1, lipid), form(1, loaded)],
        publish_extent=True,
    )
    release = cycle(
        rate=dissociation * loaded,
        per_cycle=[spend(1, loaded), form(1, pump), form(1, lipid)],
        publish_extent=True,
    )


bound = cell.stock(cytosol, "apical_atp4a_atp4b_pi45p2", U)
docking = PumpLipidBinding(pump=surface, lipid=pip2, loaded=bound).named(
    "l08b_atp4a_ppi_binding"
)
# The lipid-bound cohort keeps the free cohort's exchange cycle and its
# luminal destinations, so binding redistributes pumps without changing
# per-pump secretion. Protons, potassium, ATP and Pi come from the same
# shared pools l08_atp4a uses.
secretion = ApicalPotassiumPump(
    sites=bound, hi=h_in, ho=h_out, ki=potassium_in, ko=potassium_out,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
).named("l08b_atp4a_ppi_pump")
# `bound` is spent only by `release`; the pump above retains it as a
# catalyst and no degradation acts on it, so it needs no allocation policy.
# The policies for the two upstream pools belong with their declarations:
# `apical_atp4a_atp4b` in l08_atp4a and `surface_pi45p2` in l05_bdkrb2.
parts: tuple[Component, ...] = (docking, secretion)
start: dict[Stock, Quantity] = {bound: 0 * U}
