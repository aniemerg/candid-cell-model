"""Compare cholesterol sulfation and LPC reacylation with SOAT1 present.

Count the ester once in each of the sterol and oleoyl chain inventories.
The existing SULT2B1 and LPEAT2 modules allocate their respective donors.
No ester hydrolysis or lipid droplet transfer in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l06_scd5 import oleoyl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SterolStorage(Component):
    source = (
        "P35610 rows 249228 and 249230 IDA. PMID 32433614 supports "
        "oleoyl-CoA preference. PMC2711667 purified human ACAT1 activation "
        "by cholesterol motivates a sigmoidal term. Assume effective Hill "
        "exponent 2, midpoint 1 U accessible sterol and unsaturated acyl "
        "donor with 1/T turnover at unit inputs. No fitted membrane mole "
        "fractions or additional sterol spent on activation."
    )
    enzyme: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    store = cycle(
        rate=activity * enzyme * donor * sterol * sterol / (1 * U * U + sterol * sterol),
        per_cycle=[spend(1, sterol), spend(1, donor), form(1, ester), form(1, coa)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_soat1", U)
ester = cell.stock(cytosol, "er_cholesteryl_oleate", U)
reaction = SterolStorage(enzyme=active, sterol=cholesterol, donor=oleoyl, ester=ester, coa=coa)
supply = synthesis(active, 0.05 * U / T, source="Assume insertion balancing 1 U active sites.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T lifetime from SULT2B1.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, ester: 0 * U}
