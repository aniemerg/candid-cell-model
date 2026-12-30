"""Conditional cytosolic NMNAT3 cohort. Compare nuclear NMN delivery and
cytosolic NAD-dependent reactions at fixed NUDT12 release. The starting
NMN may also be supplied directly. Each NAD retains one NMN equivalent
and the ATP adenylate. No equilibration with matrix NAD assumed.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_nudt12 import released
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l05_dtd1 import ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CytosolicAdenylylation(Component):
    source = (
        "Q96T66 row 633138 IDA and RHEA:21360. PMID 20457531 human RBC "
        "activity and PMC4710499 mouse cytosolic localization motivate "
        "an optional cytosolic pool despite matrix annotation 633161. "
        "No claim of RBC identity or constitutive expression in nucleated "
        "cells. Assume buffered magnesium and forward conversion at 1/T "
        "with unit ATP and enzyme, matching l06_nudt12 nuclear transfer. "
        "Share twice that nominal NMN throughput."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(precursor, capacity=capacity * precursor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    salvage = cycle(rate=activity * enzyme * precursor * atp,
                    per_cycle=[spend(1, precursor), spend(1, atp), form(1, nad), form(1, ppi)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_nmnat3", U)
reaction = CytosolicAdenylylation(enzyme=active, precursor=released, atp=atp_c, nad=nad, ppi=ppi)
# NMNAT3 forms a 4-chain enzyme. Mature NMNAT3 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
nmnat3_assembly = homomer(
    "NMNAT3", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q96T66 (NMNAT3), RHEA:21360. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(nmnat3_assembly.chain, 0 * U / T, source="No sustained production in this optional pulse.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T mean lifetime from NUDT12.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
parts = (*parts, *nmnat3_assembly.parts)
start.update(nmnat3_assembly.start)
