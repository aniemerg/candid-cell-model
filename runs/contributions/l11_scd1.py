"""Compare SCD1 pulses with matched lathosterol and stearoyl-CoA.

Follow SC5D flux and oleoyl transfer to LPC. Conserve reduced plus
oxidized ER b5 and all acyl chains. Retain the one-shot b5 condition
from l02_sc5d. SCD5 retains its separate effective NADH-linked route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_scd5 import stearoyl, oleoyl
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class DiironDesaturation(Component):
    source = (
        "O00767 RHEA:19721. PMC7483794 mammalian diiron SCD1 with "
        "biphasic b5 oxidation (1.86 and 0.246/min). Resolve total "
        "electron stoichiometry only. Use the SC5D first-electron "
        "approximation and 1/T turnover at unit acyl donor and oxygen "
        "and 2 U ferrous b5. Assume proportional sharing above two "
        "pools/T and buffered water and protons."
    )
    enzyme: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ferrous, capacity=ceiling * ferrous, grant=proportional)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    desaturate = cycle(
        rate=activity * enzyme * saturated * ferrous * gas,
        per_cycle=[move(1, saturated, unsaturated), move(2, ferrous, ferric), spend(1, gas)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_diiron_scd1", U)
# R-HSA-8854942 gives the enzyme as a dimer, and PMID 15610069 reports improved
# activity and stability for the cross-linked oligomer, so the pair is the
# catalytic species here and the chain alone is silent. l11b_scd_dimer owns the
# pairing and the dimer's retirement; the state is declared with the chain, as
# its owner, to keep the two files from importing each other. The palmitoyl
# reaction in l10_palmitoleoyl reads the same dimer.
dimer = cell.stock(cytosol, "er_diiron_scd1_dimer", U)
route = DiironDesaturation(enzyme=dimer, saturated=stearoyl, unsaturated=oleoyl,
                           ferrous=reduced, ferric=oxidized, gas=oxygen)
# The holoenzyme now arrives from the translation of the
# PPARgamma-driven SCD message in l07_scd_pparg, which owns that
# source. The zero-rate optional pulse that stood here was removed.
loss = degradation(active, 0.02 / T, source="Borrow SCD5 illustrative 50 T mean lifetime.")
parts: tuple[Component, ...] = (
    route, loss,
    # Retirement of the chain and the pairing of l11b_scd_dimer both draw
    # on this pool, which translation in l07_scd_pparg fills.
    Access(pool=active).named("er_diiron_scd1_access"),
)
start: dict[Stock, Quantity] = {active: 0 * U, dimer: 0 * U}

parts = (*parts, *shared_draws(dimer))
