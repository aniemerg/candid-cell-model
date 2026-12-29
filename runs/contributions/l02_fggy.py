"""Divert free ribose from RBKS into the CDP-ribitol substrate pool.

R-HSA-9940844 is the l02_crppa activation step. Interpret its active
unit as an assembled dimer. PMID 38140954 identifies an AKR1B1-dependent
ribose route in HEK293T. PMC4873967 Fig 4d supports FGGY contribution
to CDP-ribitol with available ribitol. Human FGGY favors D-ribulose
(UniProt Q96C11, reported ribitol activity 2.4 micromol/min/mg).
Use only the ribitol side activity here and leave its share of basal
flux unresolved. No conversion from specific activity to model time.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_rbks import ribose
from runs.contributions.l02_akr1b1 import enzyme
from runs.contributions.l02_crppa import substrate
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RibitolSupply(Component):
    source = (
        "Assume dilute ribose, buffered protons and Mg. Match the RBKS "
        "unit-input 1/T hazard for reduction. Assume 0.25/T for weaker "
        "kinase side activity at unit loads. Shared redox demand with "
        "glucose reduction, neglecting enzyme saturation by mixed sugars."
    )
    reductase: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    ribose: Stock = reads_amount(U)
    polyol: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    phosphorylation = parameter(0.25 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ribose, capacity=limit * ribose, grant=proportional)
    reduce = cycle(rate=reduction * reductase * reduced * ribose,
                   per_cycle=[move(1, ribose, polyol), move(1, reduced, oxidized)], publish_extent=True)
    activate = cycle(rate=phosphorylation * kinase * atp * polyol,
                     per_cycle=[move(1, polyol, phosphorylated), move(1, atp, adp)], publish_extent=True)


ribitol = cell.stock(cytosol, "free_ribitol", U)
fggy = cell.stock(cytosol, "active_fggy", U)
route = RibitolSupply(reductase=enzyme, kinase=fggy, ribose=ribose, polyol=ribitol,
                      phosphorylated=substrate, reduced=nadph, oxidized=nadp, atp=atp_c, adp=adp_c).named("fggy_ribitolsupply")
parts: tuple[Component, ...] = (
    route,
    synthesis(fggy, 0.05 * U / T, source="Assume balanced production at unit kinase."),
    degradation(fggy, 0.05 / T, source="Match RBKS illustrative 20 T lifetime."),
)
# Withhold preloaded Golgi CDP-ribitol. At equal ribose, ATP, CTP and
# NADPH pulse compare RBKS capture and CRPPA output across reductase
# supply. Each redirected pentose retains five carbons through activation.
start: dict[Stock, Quantity] = {ribitol: 0 * U, fggy: 1 * U}
