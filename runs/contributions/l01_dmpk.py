"""Cardiac SR DMPK diverts a PLN pentamer from monomer release.

Compare SERCA uptake and PKA substrate supply at fixed starting
pentamers with or without DMPK. Count five chains per pentamer in
either state and one per free monomer. Count one ATP per marked chain.
Follow the early pulse before dephosphorylation or mixed reassembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_pkig import modified
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_serca import pentamer, assembly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PentamerModification(Component):
    source = (
        "Q09013, R-HSA-5578777 specifies PLN pentamer and Ser16 product. "
        "PMID 15598648 supports cardiac SR localization and phosphorylation "
        "in mouse. Assume full occupancy after a single limiting encounter, "
        "five transfers with buffered protons. At unit ATP and active DMPK "
        "match the 0.05/T basal pentamer dissociation rate, allowing twice "
        "that combined demand. Assume unchanged release of marked chains."
    )
    kinase: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(0.2 / T, nonnegative=True)
    access = share(five, capacity=ceiling * five, grant=proportional)
    activity = parameter(0.05 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * five * atp,
                   per_cycle=[move(1, five, marked), move(5, atp, adp)], publish_extent=True)
    release = cycle(rate=assembly.dissociation * marked,
                    per_cycle=[spend(1, marked), form(5, single)], publish_extent=True)


active = cell.stock(cytosol, "sr_active_dmpk", U)
marked = cell.stock(cytosol, "sr_pln_pentamer_five_pser16", U)
route = PentamerModification(kinase=active, five=pentamer, marked=marked,
                             single=modified, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional SR-associated kinase cohort."),
    degradation(active, 0.05 / T, source="Illustrative 20 T residence as for PKA."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
