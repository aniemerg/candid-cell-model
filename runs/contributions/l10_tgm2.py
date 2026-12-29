"""Capture a finite fibronectin pulse as matrix sites for existing alphaVbeta6.

PMID 18604470 reports TG2-mediated fibronectin polymerization and adhesion
in a mouse osteoblast model. Transfer the crosslinking capability only.
Hypothesize each paired fibronectin equivalent retains one accessible site
for the human receptor. Exclude direct TGM2 coreceptor action and assume
that incorporated material resists local washout over the pulse. Free FN
can leave. This is a retention comparison, not a proteolytic half-life.

Compare equal pulses at different active TGM2. Free + removed + vacant +
bound counts the total fibronectin site equivalents, including the existing
matrix. Index external quantities like l12_avb6, separate from cytosolic NH4.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l12_avb6 import vacant
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FibronectinCapture(Component):
    source = (
        "R03 P21980 GO:0003810 ISS 204664 and ECM IDA 204765,204769. "
        "Count one intermolecular isopeptide bond and one ammonium per pair. "
        "Assume permissive calcium. Choose equal initial FN losses to linkage "
        "and washout at unit enzyme and substrate, up to two pools per T."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    removed: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    washout = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    sharing = share(substrate, capacity=ceiling * substrate, grant=proportional)
    link = cycle(
        rate=activity * active * substrate * substrate,
        per_cycle=[spend(2, substrate), form(2, sites), form(1, ammonium)],
        publish_extent=True,
    )
    clear = flow(source=substrate, target=removed, rate=washout * substrate, publish_total=True)


active, free, removed, ammonium = (
    cell.stock(cytosol, "pericellular_" + name, U)
    for name in ("active_tgm2", "mobile_fn", "removed_fn", "tgm2_ammonium")
)
capture = FibronectinCapture(active=active, substrate=free, sites=vacant, ammonium=ammonium, removed=removed)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced TGM2 arrival and activation.")
loss = degradation(active, 0.1 / T, source="Assume 10 T mean active lifetime.")
parts: tuple[Component, ...] = (capture, supply, loss)
# One illustrative mobile FN pulse with no prior washout or released ammonium.
start: dict[Stock, Quantity] = {active: 1 * U, free: 1 * U, removed: 0 * U, ammonium: 0 * U}
