"""An optional anhydrofructose pulse competes for cytosolic NADPH.

Q96JD6 rows 616789–90 (ISS and IEA, RHEA:20665), GO:0005829. BRENDA
EC 1.1.1.263 literature 207965 (https://brenda-enzymes.org/literature.php?r=207965)
lists a 0.44 mM 1,5-anhydro-D-fructose Km for pig liver enzyme with poor
NADH activity. Borrow this half-point under the l02_akr1b1 illustrative
1 mM/U sugar mapping. Human kinetics and endogenous supply remain unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnhydrosugarReduction(Component):
    source = (
        "Q96JD6 GO:0050571. Use only NADPH, selecting the net reduction "
        "direction. Buffer protons and neglect downstream clearance. Match "
        "the AKR1B1 low-cofactor hazard at saturating sugar and 1 U enzyme."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    half = parameter(0.44 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # AKR1E2 Q96JD6, human apparent Km 166 uM for NADPH, PMID 15118078.
    # Assume 100 micromolar per U for nadph. Retain the original low-substrate slope.
    apparent_akr1e2_donor = parameter(1.66 * U, within=(1e-8, 100000))
    reduce = cycle(
        rate=(activity * active * donor * substrate / (half + substrate))
                 * apparent_akr1e2_donor / (apparent_akr1e2_donor + donor),
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, product), form(1, oxidized)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_akr1e2", U)
substrate = cell.stock(cytosol, "anhydrofructose", U)
product = cell.stock(cytosol, "anhydroglucitol", U)
route = AnhydrosugarReduction(active=active, substrate=substrate, product=product,
                             donor=nadph, oxidized=nadp)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Match AKR1B1 assumed balanced active delivery."),
    degradation(active, 0.1 / T, source="Borrow AKR1B1 mean residence of 10 T."),
)
# Compare TXNRD1 and AKR1B1 extents at matched glucose and NADPH supply.
# Each new polyol counts one NADPH debit. No anhydrosugar pulse by default.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}


# AKR1E2 (UniProt Q96JD6, RHEA:20665) supplies the cytosol pool read by
# AnhydrosugarReduction.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AKR1E2", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
