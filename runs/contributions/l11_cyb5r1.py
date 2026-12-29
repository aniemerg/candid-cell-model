"""Conditional ER-facing fraction of CYB5R1.

Compare SCD1 and LDH with equal NADH and a fixed CYB5R4 input.
Count b5 across both oxidation states and NADH plus NAD. One NADH
supplies two one-electron reductions. No heme or FAD consumption.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_sc5d import reduced, oxidized
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_cyb5r4 import B5Recharging
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MembraneRecharge(B5Recharging):
    source = (
        "Q9UHQ9 RHEA:46680. PMC9706631 reports predicted ER localization. "
        "Treat b5 access as conditional. Assume loaded FAD, buffered H+ "
        "and the CYB5R4 1 U/T rate at 2 U ferric b5 and unit other inputs. "
        "PMID 35579278 EV2 Table 3 row 9902 estimates 2.3 million total "
        "copies per hepatocyte, unresolved active ER fraction and ploidy. "
        "PMID 29449567 Data 2 row 1107 gives hepatocyte half-lives "
        "136.746 and 148.636 h. Neither copies/U nor hours/T calibrated."
    )


class FerricAccess(Component):
    source = "Assume proportional access above combined unit-enzyme demand of two pools/T."
    ferric: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ferric, capacity=limit * ferric, grant=proportional)


active = cell.stock(cytosol, "er_accessible_cyb5r1", U)
parts: tuple[Component, ...] = (
    FerricAccess(ferric=oxidized),
    MembraneRecharge(enzyme=active, ferric=oxidized, ferrous=reduced, donor=nadh, spent=nad),
    synthesis(active, 0 * U / T, source="Optional ER enzyme pulse."),
    degradation(active, 0.02 / T, source="Borrow CYB5R4 illustrative 50 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
