"""Neuronal ARID1B-SMARCA2 assembly competes for ACTL6B and shared ATP.

CPX-1220 Description and roster (ECO:0005547), multiplicities unresolved.
PMID 12368262 places BAF53b with alternative ATPases including BRM in
postmitotic vertebrate neurons. Assume one ACTL6B and one SMARCA2 unit
per functional set. Count the remaining partners as an available ARID1B
complement. Neither its abundance nor rate is inferred from the study.

For a neuronal comparison supply 0.5 U each of free ACTL6B and brain
complement, with muscle partners absent and SMARCA2 available. Contrast
absent brain complement. PBAF then competes for ACTL6B without borrowing
SMARCA2. The optional scaffold cohort is closed during the short run.
SMARCA2 turnover stays with its owner and requires release from the complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l07_pbaf import actl6b, smarca2
from runs.contributions.l07_dpf3 import MuscleAssembly
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class NeuronalAssembly(MuscleAssembly):
    source = "CPX-1220. Borrow the PBAF-scale association and release from the muscle variant."


class NeuronalOpening(Component):
    source = (
        "CPX-1220. Assume net opening with one effective ATP per transition, "
        "using the PBAF comparison rate and rapid nucleocytosolic ATP exchange."
    )
    enzyme: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    remodel = cycle(
        rate=activity * enzyme * closed * atp,
        per_cycle=[spend(1, closed), spend(1, atp), form(1, opened), form(1, adp), form(1, phosphate)],
        publish_extent=True,
    )


brain = cell.stock(nucleus, "brain_arid1b_complement", U)
nbaf = cell.stock(nucleus, "brain_arid1b_smarca2", U)
start: dict[Stock, Quantity] = {brain: 0 * U, nbaf: 0 * U}
assembly = NeuronalAssembly(complement=brain, actin_like=actl6b, motor=smarca2, assembled=nbaf)
opening = NeuronalOpening(
    enzyme=nbaf, closed=ac.closed, opened=ac.opened, atp=atp_c, adp=adp_c, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (assembly, opening)
