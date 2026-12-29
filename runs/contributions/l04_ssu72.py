"""A second exit for the existing optional termination pause.

PMID 20861839 resolves human symplekin, SSU72 and a Ser5-phosphorylated
CTD peptide with a cis peptide bond at the adjacent proline. Represent
rapid isomer exchange by an accessible fraction. Assume one effective
site as for PNUTS, with remaining reset steps fast. The polymerase has
already made its RNA. Either phosphatase releases it once to the same
free pool with one phosphate. Water and nuclear exchange are implicit.
Use a positive l04_pnuts fraction for this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import l04_pnuts as termination
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CTDReset(Component):
    source = (
        "Q9NP77 RHEA:20629. Assume 10% cis accessibility, "
        "unit PNUTS-like rate for accessible sites and a 2/T ceiling "
        "for competing phosphatases. No cis population measured here."
    )
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    cis = parameter(0.1, within=(0, 1))
    activity = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(paused, capacity=limit * paused, grant=proportional)
    hydrolyze = cycle(
        rate=activity * enzyme * paused * cis,
        per_cycle=[move(1, paused, polymerase), form(1, phosphate)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_ssu72_symplekin", U)
parts: tuple[Component, ...] = (
    CTDReset(enzyme=active, paused=termination.terminating, polymerase=ac.free, phosphate=phosphate_c),
    synthesis(active, 0.1 * U / T, source="Assume nuclear supply of active complexes."),
    degradation(active, 0.1 / T, source="Borrow 10 T nuclear CPSF73 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
