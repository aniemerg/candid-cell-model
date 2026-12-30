"""Resolve endonucleolysis within the supplied surveillance cohort.

R-HSA-927830, Huntzinger et al. and Eberle et al. support SMG6 cleavage
and downstream XRN1 clearance. Model the SMG5/7-associated branch only,
without requiring a constitutive trimer. Interception competes with
POP2 handoff on the same bound substrate. Return one dimer and the
reader with dephosphorylation implicit. Keep the capped upstream fragment
for subsequent processing and count the downstream fragment separately
through digestion. One cut yields two ends, not two RNA equivalents.

Use a 1/T cleavage hazard at unit SMG6, half the POP2 hazard at unit
enzyme. Free water and divalent ions buffered. No ATP debit for hydrolysis.

Q86US8 docking step (untested). Okada-Katsuhata et al. 2012 (Nucleic
Acids Res 40:1251, human cells): phosphorylated UPF1 carries separate
platforms, the N-terminal one for the SMG6 14-3-3-like domain and the
C-terminal one for SMG5-SMG7, so both can sit on one UPF1. Resolve the
SMG6-occupied substrate before cleavage (GO:0004521 IDA, PMID 19060897).
Limiting site: one SMG6 platform per phospho-UPF1 on a bound message.
Limiting subunit at high substrate: the finite active SMG6, now held
while docked. A docked message is outside the POP2 handoff of l10_smg7
until it is cut or SMG6 leaves, so docking shifts messages from the
decapping branch to the endonucleolytic one. The EJC contact of SMG6
(GO:0035145, PMID 20930030) is not resolved: this cohort returns its EJC
before this stage.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import l04_dcp2 as decay, l04_smg1 as nmd, l10_smg7 as branch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class NMDIncision(Component):
    source = (
        "R-HSA-927830. Share three substrate pools per T as for SMG7 "
        "recruitment. Nucleic Acids Res 40:1251 for the SMG6 platform. "
        "No affinity or turnover is converted. Assumed: 2/(U T) docking, "
        "1/T undocking and 1/T cleavage of the docked message, chosen so "
        "the dilute limit docking * cleavage / (undocking + cleavage) "
        "keeps the earlier 1/(U T) hazard at unit SMG6. SMG6 is retained "
        "and returns on cleavage or undocking."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    # Docking and first-order loss both draw on free SMG6.
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    docking = parameter(2 / (U * T), nonnegative=True)
    undocking = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    dock = cycle(
        rate=docking * enzyme * substrate,
        per_cycle=[move(1, substrate, docked), spend(1, enzyme)],
    )
    undock = cycle(
        rate=undocking * docked,
        per_cycle=[move(1, docked, substrate), form(1, enzyme)],
    )
    incise = cycle(
        rate=cleavage * docked,
        per_cycle=[spend(1, docked), form(1, enzyme), form(1, dimer), form(1, reader),
                   form(1, upstream), form(1, downstream)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_smg6", U)
# Also receives the capped pieces of guide-directed AGO2 cuts (l04_risc_slicing).
upstream = cell.stock(cytosol, "smg6_capped_fragment", U)
# One SMG6 on the N-terminal platform of a message that also holds SMG5-SMG7.
docked = cell.stock(cytosol, "smg6_smg5_smg7_upf1_rna", U)
incision = NMDIncision(
    enzyme=active, substrate=branch.bound, docked=docked, dimer=branch.dimer, reader=nmd.upf1,
    upstream=upstream, downstream=decay.smg6_body,
)
# SMG6 (UniProt Q86US8, GO:0004521) supplies the cytosol pool read by NMDIncision.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "SMG6", active, 0.1 * U / T,
    source='Effective cytosolic SMG6 supply.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    incision,
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow POP2 replacement scale."),
)
start: dict[Stock, Quantity] = {active: 1 * U, upstream: 0 * U, docked: 0 * U}
start.update(expression_birth.start)

parts = (*parts, *shared_draws(upstream))
