"""Q9H467, PMID 21572428. Transfer the human cell observation
of CUEDC2-associated ESR1 proteasomal loss to a conditional nuclear
pulse. Select ligand-occupied promoter-free ESR1 dimers only. Compare
TFF1 output and PIAS1 competition. Count two receptor chains per dimer
and one per tagged, occupied or processed unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ReceptorCommitment(Component):
    source = (
        "Count CUEDC2 with competent unresolved ubiquitination partners "
        "as one active recruitment unit. No catalytic transfer assigned "
        "to isolated CUEDC2. Assume rapid dimer dissociation on tagging "
        "with one donor package per chain, 1 T encounter and 2 T escape "
        "as for BTRC. Lump sequential transfers into one commitment "
        "at 0.5/T per unit donor."
    )
    unit: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * unit * dimer,
                 per_cycle=[spend(1, unit), spend(1, dimer), form(1, held)])
    release = cycle(rate=off * held, per_cycle=[spend(1, held), form(1, unit), form(1, dimer)])
    tag = cycle(rate=transfer * held * donor,
                per_cycle=[spend(1, held), spend(2, donor), form(1, unit), form(2, tagged)],
                publish_extent=True)


unit, held, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "cuedc2_ubiquitination_units", "cuedc2_esr1_dimer", "tagged_esr1_chains",
        "proteasome_esr1", "esr1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ReceptorCommitment(unit=unit, dimer=esr1, held=held, donor=nuclear_donor, tagged=tagged),
    Access(pool=unit).named("cuedc2_access"),
    Access(pool=held).named("cuedc2_esr1_access"),
    synthesis(unit, 0 * U / T, source="Optional competent nuclear CUEDC2 pulse."),
    degradation(unit, 0.1 / T, source="Borrow 10 T idle ligase lifetime."),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_esr1"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_esr1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (unit, held, tagged, busy, products)}
