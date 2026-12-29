"""Collecting duct CLDN8 recruits CLDN4 to conduct chloride.

With fixed CLDN4 and TJP1, pulse CLDN8 and compare chloride available
to basolateral KCC4. Count chloride in lumen, bath and cytoplasm.
Junctional flux bypasses cytoplasm and retains both partners.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_tjp1 import docked, linked
from runs.contributions.l06_slc6a14 import chloride_out
from runs.contributions.l08_cldn15 import ParacellularReturn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Recruitment(Component):
    source = (
        "P56748 RHEA:29823. PMID 20921420 mouse collecting duct cells, "
        "CLDN4 anion channel requires CLDN8 for junctional localization. "
        "Transfer dependency to human. Use one equivalent each per "
        "competent unit, molecular stoichiometry unknown. Assume recruitment "
        "and release at 0.5/T at unit inputs and free access up to 1 pool/T."
    )
    scaffold: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    available = share(scaffold, capacity=limit * scaffold, grant=proportional)
    mobile = share(pore, capacity=limit * pore, grant=proportional)
    bind = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * scaffold * pore,
                    per_cycle=[move(1, pore, pair), spend(1, scaffold)], publish_extent=True)
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, pore), form(1, scaffold)])


class DuctChloride(ParacellularReturn):
    source = (
        "Borrow CLDN17 equal volumes, zero voltage, 0.05/(U T) permeability "
        "and 0.5 U TJP1 midpoint. Assume opposing strand available. "
        "Reverse denotes absorption. Surface bath represents interstitium."
    )


cldn8, cldn4, complexed, lumen = (
    cell.stock(cytosol, name, U) for name in (
        "duct_mobile_cldn8", "duct_mobile_cldn4", "duct_junction_cldn4_cldn8", "collecting_duct_luminal_chloride",
    )
)
parts: tuple[Component, ...] = (
    Recruitment(scaffold=cldn8, pore=cldn4, pair=complexed).named("cldn8_recruitment"),
    DuctChloride(channels=complexed, docked=docked, linked=linked, lumen=lumen, serosa=chloride_out),
    *(part for protein in (cldn4, cldn8) for part in (
        synthesis(protein, 0 * U / T, source="Optional collecting duct pulse."),
        degradation(protein, 0.1 / T, source="Borrow CLDN17 10 T lifetime for free forms."),
    )),
)
start: dict[Stock, Quantity] = {cldn8: 0 * U, cldn4: 0 * U, complexed: 0 * U, lumen: 3 * U}
