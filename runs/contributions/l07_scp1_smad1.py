"""A finite SCP1 encounter competes with polymerase CTD reset.

OPM-Q9GZU7-Q15797. PMID 16882717 supports human SCP1 binding and
C-terminal dephosphorylation of SMAD1. Assume access before CBP
capture and dissociation on editing one chain as in SCP2. Borrow
the encounter lifetime from CBP and keep both water and Mg buffered.

At fixed SCP1 compare free polymerase recovery with increasing BMP
receptor occupancy. Count bound SCP1 in its enzyme total, two marked
SMAD1 and one SMAD4 per encounter. One editing event releases two
phosphates, one export cargo and one still-activated SMAD1. Transport
of the reset chain remains with RANBP3L.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_ctdsp1 import active
from runs.contributions.l07_ctdsp2 import heterotrimer, cargo, smad1_p, smad4, phosphate_c
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class ScpOneDock(BAF45Binding):
    source = "Assume CBP capture scale 1/(U T) and release at 0.5/T."


class ScpOneCleavage(Component):
    source = "Assume equal 0.5/T hazards of editing and release to match dilute SCP2 flux."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    reset: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.5 / T, nonnegative=True)
    edit = cycle(rate=k * held, per_cycle=[
        spend(1, held), form(1, enzyme), form(1, reset),
        form(1, remaining), form(1, partner), form(2, pi),
    ], publish_extent=True)


held = cell.stock(nucleus, "scp1_phospho_smad1_smad4", U)
parts: tuple[Component, ...] = (
    ScpOneDock(scaffold=heterotrimer, partner=active, assembled=held),
    ScpOneCleavage(held=held, enzyme=active, reset=cargo, remaining=smad1_p,
                   partner=smad4, pi=phosphate_c),
    RemodelerAccess(pool=active).named("scp1_free_access"),
    RemodelerAccess(pool=held).named("scp1_smad_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
