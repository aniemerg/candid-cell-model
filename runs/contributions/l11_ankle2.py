"""Mitotic exit pulse while chromatin is accessible to ER membrane
proteins. Compare soluble lamin use by LAP2alpha and PP2A core access
by B56 during ANKLE2 recruitment. Count anchored in scaffold and
phosphatase totals. Each bridge retains a BANF1 dimer, one lamin
contact and one emerin site. No chromatin consumption inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_lap2 import lamin
from runs.contributions.l09_b56a import core
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnvelopeReassembly(Component):
    source = (
        "Q86XL3 PMID 22770216 ANKLE2 supports PP2A-dependent "
        "BAF dephosphorylation. Transfer competition with B55 from "
        "fly evidence PMC11835388 to human A/C cores. Nuclear index "
        "denotes chromosome-facing ER contacts before closure. PMID "
        "18628300 human telophase BAF assembly with lamin A and emerin. "
        "Assume low VRK1, one effective phosphate per chain, water "
        "buffered, two sequential hydrolyses at half unit rate and "
        "a stable chromatin bridge using soluble lamin A equivalents. "
        "Borrow PTPA unit encounters and 2 T residence."
    )
    scaffold: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    lamin: Stock = reads_amount(U)
    emerin: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * scaffold * phosphatase,
                 per_cycle=[move(1, scaffold, anchored), spend(1, phosphatase)])
    leave = cycle(rate=release * anchored,
                  per_cycle=[move(1, anchored, scaffold), form(1, phosphatase)])
    erase = cycle(rate=turnover * anchored * marked,
                  per_cycle=[move(1, marked, dimer), form(2, pi)], publish_extent=True)
    assemble = cycle(rate=capture * dimer * lamin * emerin,
                     per_cycle=[move(1, dimer, bridge), spend(1, lamin), spend(1, emerin)],
                     publish_extent=True)


scaffold, anchored, marked, dimer, emerin, bridge = (
    cell.stock(nucleus, name, U) for name in (
        "er_ankle2_sites", "ankle2_pp2a_ac", "phospho_banf1_dimers",
        "available_banf1_dimers", "emerin_envelope_sites", "chromatin_banf1_lamin_emerin",
    )
)
parts: tuple[Component, ...] = (
    EnvelopeReassembly(scaffold=scaffold, phosphatase=core, anchored=anchored, marked=marked,
                       dimer=dimer, lamin=lamin, emerin=emerin, bridge=bridge, pi=phosphate_c),
    Access(pool=lamin).named("nucleoplasmic_lamin_access"),
    Access(pool=scaffold).named("ankle2_access"),
    # One policy for the dephosphorylated BANF1 dimer, spent by the
    # chromatin bridge here and by VRK1 phosphorylation (l06_vrk1_banf1).
    Access(pool=dimer).named("available_banf1_dimer_access"),
    synthesis(scaffold, 0 * U / T, source="Optional ER-associated mitotic exit cohort."),
    degradation(scaffold, 0.1 / T, source="Borrow PTPA 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, anchored, marked, dimer, emerin, bridge)}
