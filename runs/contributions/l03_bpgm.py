"""P07738 RHEA:17765. Conditional erythroid Rapoport-Luebering
shunt. Count mature dimer catalytic sites once across both activities.
Blood-cell context applies only to this branch. No hemoglobin binding.

P07738, PMIDs 10477269 and 21045285.
Read cytosolic citrate, distinct from matrix citrate. Inhibition
is annotated for BPGM. Applying the same response to both activities
at fixed pH is provisional. Reduce both turnover rates even
at high substrate. Use a reference citrate
scale of 1 U and limiting residual fraction 0.25. The cited
phosphatase substrate midpoint is not a citrate affinity.
Regulatory binding is rapid. Neglect sequestration of the signal.
The original enzyme inventory and reaction balances are retained.
"""

from runs.contributions.l03_slc25a1 import citrate_c as feedback_citrate
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l10_gapdh import bpg, pg3
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BPGShunt(Component):
    source = (
        "P07738, PMIDs 10477269 and 21045285. Assume rapid regulatory occupancy. "
        "PMC8972806 Table 2 human phosphatase assay pH 7.5, fixed "
        "50 micromolar 2-phosphoglycolate. Apparent 2,3-BPG Km 103 "
        "micromolar gives 1.03 U at 100 micromolar/U. Assume competing "
        "substrates with similar weights and slower hydrolysis to reveal "
        "transient storage. Buffer water, activator and protons."
    )
    sites: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    signal_half = parameter(1 * U, within=(0.0001, 1000))
    residual = parameter(0.25, within=(0, 1))
    _signal = citrate / signal_half
    _weight = _signal
    _response = (1 + residual * _weight) / (1 + _weight)
    make = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(0.2 / T, nonnegative=True)
    _bound = sites * _response / (1 * U + donor + reserve / 1.03)
    divert = flow(source=donor, target=reserve, rate=make * _bound * donor, publish_total=True)
    release = cycle(
        rate=hydrolysis * _bound * reserve / 1.03,
        per_cycle=[move(1, reserve, product), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_bpgm_sites", U)
reserve = cell.stock(cytosol, "bisphosphoglycerate_2_3", U)
route = BPGShunt(
    citrate=feedback_citrate,
    sites=active,
    donor=bpg,
    reserve=reserve,
    product=pg3,
    pi=phosphate_c,
)
# BPGM forms a 2-chain enzyme. Mature BPGM counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
bpgm_assembly = homomer(
    "BPGM", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P07738 (BPGM), RHEA:17765. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(bpgm_assembly.chain, 0 * U / T, source="Optional erythroid enzyme cohort, no translation."),
    degradation(active, 0.05 / T, source="Illustrative PGK1-like 20 T mean lifetime."),
)
# Vary BPGM at fixed GAPDH supply and compare PGK1 ATP production.
# Each full shunt turn supplies 3-PG and Pi without phosphorylating ADP.
start: dict[Stock, Quantity] = {active: 0 * U, reserve: 0 * U}
parts = (*parts, *bpgm_assembly.parts)
start.update(bpgm_assembly.start)
