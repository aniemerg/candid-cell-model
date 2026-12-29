"""Q9NRP7. Activated ciliary kinase pulse in a permissive Hedgehog state.

PMC6736714 reports signal-dependent phosphorylation of endogenous
Gli3 in mouse fibroblasts and involvement of STK36. PMID 10075717
supports full-length GLI3 interaction with CBP. Assume one effective
STK36 serine transfer licenses nuclear entry with subsequent steps
permissive. Exclude repressor processing, additional CK1 sites and
ULK3 redundancy. No target transcription inferred.

Ciliary exit and nuclear import were one lumped 1 T step. Exit now ends
in a cytosolic phospho-GLI3 pool and the carrier-dependent import is
l11_gli3_import's, so a run that wants nuclear GLI3 supplies a KPNA1
cohort as well as the Hedgehog input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.acetylation import crebbp
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class GliActivation(Component):
    source = (
        "Supply cilium-localized full-length GLI3. Assume rapid nucleotide "
        "exchange with cytosol, buffered protons and 1 T phosphorylation "
        "at unit kinase and ATP. Resolve ciliary exit over 1 T into the "
        "cytosol; nuclear import is the carrier-dependent step owned by "
        "l11_gli3_import. Model one CBP equivalent per recruited GLI3 with "
        "unit encounter at 1 U and 2 T residence. Retain phosphate during pulse."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exited: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=transfer * kinase * substrate * atp,
                   per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    transit = flow(source=marked, target=exited, rate=entry * marked)
    bind = cycle(rate=capture * nuclear * cbp,
                 per_cycle=[move(1, nuclear, complexed), spend(1, cbp)])
    detach = cycle(rate=off * complexed, per_cycle=[move(1, complexed, nuclear), form(1, cbp)])


active = cell.stock(cilium, "active_stk36", U)
gli3 = cell.stock(cilium, "full_length_gli3", U)
marked = cell.stock(cilium, "phospho_gli3", U)
# Ciliary exit ends here. l11_gli3_import carries this pool through KPNA1,
# KPNB1 and nuclear Ran-GTP into the nuclear pool below.
exited = cell.stock(cytosol, "phospho_gli3", U)
nuclear = cell.stock(nucleus, "phospho_gli3", U)
complexed = cell.stock(nucleus, "phospho_gli3_crebbp", U)
route = GliActivation(kinase=active, substrate=gli3, marked=marked, exited=exited, nuclear=nuclear,
                      cbp=crebbp, complexed=complexed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional activated kinase pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T mean active lifetime."),
)
# Compare CBP acetylation at constant GLI3. Count all five GLI3 states,
# the cytosolic one included.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, gli3, marked, exited, nuclear, complexed)}
