"""Postmitotic ARID1A complexes can divert ACTL6B, SMARCA2 and ATP.

CPX-1203 Description (ECO:0005547) suggests repression in this context.
PMC4699898, ARID occupancy and expression studies, motivates distinct
target sets rather than assigning universal closure to ARID1A. Assume
remodeling outside the pooled opening assay. No direct closing flux is
inferred. The effect on shared open chromatin comes from competition
with the existing neuronal ARID1B route and other ATP consumers.

Supply 0.5 U each ACTL6B and brain ARID1B partners. Add 0.5 U ARID1A
partners and compare both assembled cohorts and total ATP use. Closed
structural sets and reversible assembly follow CPX-1220. Unknown (0)
counts are grouped as one functional complement per assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_nbaf import NeuronalAssembly
from runs.contributions.l07_pbaf import actl6b, smarca2
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class AlternativeRemodeling(Component):
    source = (
        "CPX-1203. Assume 1 U buffered alternative templates. Borrow the "
        "CPX-1220 ATP cost and rate at that availability, with rapid "
        "nucleocytosolic ATP exchange. Count work, not transcription events."
    )
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * active * atp,
        per_cycle=[spend(1, atp), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


arid1a = cell.stock(nucleus, "brain_arid1a_complement", U)
active = cell.stock(nucleus, "brain_arid1a_smarca2", U)
start: dict[Stock, Quantity] = {arid1a: 0 * U, active: 0 * U}
assembly = NeuronalAssembly(
    complement=arid1a, actin_like=actl6b, motor=smarca2, assembled=active,
).named("assemble_1203")
remodeling = AlternativeRemodeling(active=active, atp=atp_c, adp=adp_c, phosphate=phosphate_c)
parts: tuple[Component, ...] = (assembly, remodeling)
