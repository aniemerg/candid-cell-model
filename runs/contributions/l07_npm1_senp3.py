"""Nucleolar SENP3 restores a processing-competent NPM1 fraction.

R-HSA-4086059 and PMC2267381. Human cell evidence supports SUMO2/3
editing by SENP3 and impaired 32S processing with persistent tagging,
without a required location change. Resolve a single effective tag
without assuming K263, a chain, or paralog preference. Select the
p14ARF-facilitated fraction only. Reuse nuclear UBC9 and NPM1.
An optional interphase SENP3 pulse excludes the cytosolic mitotic
context of l10_passenger_sumo. No movement between phases modeled.

Localize the observed impairment to entry into the TEX10/NOL9 route
as a hypothesis. Multiply its existing request by the fraction of
untagged units among a buffered 1 U background plus these NPM1 forms.
No direct rixosome inhibition inferred. Hold 32S input, TEX10, ARF
and E2 charge fixed initially and compare absent to 0.5 U SENP3.
Follow hydroxyl formation and recovery of NPM1 for NMD3. Each
modified unit holds one NPM1 and one SUMO, returns UBC9 at transfer
and releases the correct mature paralog on editing.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs.contributions import l07_npm1 as n, l04_nol9 as processing, l09_arf as regulator
from runs.contributions import l10_sumo2 as two, l10_sumo3 as three
from runs.contributions.l07_topors import Sin3aReset
from runs.contributions.l09_pias4 import VhlSumoylation
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NpmFacilitation(VhlSumoylation):
    source = "PMC2267381. Assume effective ARF facilitation at 1/(U² T), without assigning E3 activity."


class NpmRelease(Sin3aReset):
    source = "PMC2267381. Borrow SENP1 1/(U T) editing for SENP3. Water implicit."


class NpmProcessing(Component):
    source = "Assume rapid access to one processing unit per NPM1, with 1 U unaffected reserve."
    cut: Flow = reads_flow(U / T)
    plain: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    adjust = control(target=cut, replace=cut.baseline * (1 * U + plain) / (1 * U + plain + second + third))


senp3 = cell.stock(nucleus, "nucleolar_interphase_senp3", U)
second = cell.stock(nucleus, "npm1_sumo2", U)
third = cell.stock(nucleus, "npm1_sumo3", U)
parts: tuple[Component, ...] = (
    synthesis(senp3, 0 * U / T, source="Optional interphase nucleolar SENP3 pulse."),
    degradation(senp3, 0.1 / T, source="Assume 10 T lifetime as for the mitotic cohort."),
    NpmProcessing(cut=processing.route.cleave, plain=n.npm1, second=second, third=third),
)
for name, pool, tagged in (("npm1_sumo2", two, second), ("npm1_sumo3", three, third)):
    parts += (
        NpmFacilitation(ligase=regulator.arf, donor=pool.charged, discharged=n.free,
                        client=n.npm1, modified=tagged).named(name + "_transfer"),
        NpmRelease(protease=senp3, tagged=tagged, plain=n.npm1, sumo=pool.mature).named(name + "_release"),
    )
start: dict[Stock, Quantity] = {senp3: 0 * U, second: 0 * U, third: 0 * U}
