"""MAR04103 RHEA:10389. Purified human PCK2, PMC5613351 Fig 3A-E
and kinetics table. Apparent Km in micromolar: 8.7 OAA, 29 GTP,
585 PEP, 8.6 GDP and 17454 bicarbonate in the reverse assay.
Use 8.7 micromolar per U locally for the first four substrates.
Do not equate bicarbonate and dissolved CO2. Assume Mn and Mg
replete. Leave PEP transport unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mto1 import gtp, gdp
from runs.contributions.l03_pdk4 import oxaloacetate
from runs.contributions.l10_idh3 import co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPCK(Component):
    source = (
        "Use a shared occupancy denominator for competing carbon and "
        "nucleotide substrates. Assume unit CO2 midpoint. Scale reverse "
        "to forward with PEP and OAA apparent kcat 18.8 and 32 per s, "
        "respectively. Use illustrative 1/T forward at saturation. "
        "Initial rate approximation without a fitted equilibrium."
    )
    sites: Stock = reads_amount(U)
    oaa: Stock = reads_amount(U)
    pep: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    k = parameter(1 / T, nonnegative=True)
    _carbon = 1 * U + oaa + (8.7 / 585) * pep
    _purine = 29 / 8.7 * U + gtp + (29 / 8.6) * gdp
    release = cycle(rate=k * sites * oaa / _carbon * gtp / _purine,
                    per_cycle=[move(1, oaa, pep), move(1, gtp, gdp), form(1, gas)], publish_extent=True)
    capture = cycle(rate=(18.8 / 32) * k * sites * (8.7 / 585) * pep / _carbon
                    * (29 / 8.6) * gdp / _purine * gas / (1 * U + gas),
                    per_cycle=[move(1, pep, oaa), move(1, gdp, gtp), spend(1, gas)], publish_extent=True)


active = cell.stock(matrix, "active_pck2", U)
pep = cell.stock(matrix, "phosphoenolpyruvate", U)
route = MatrixPCK(sites=active, oaa=oxaloacetate, pep=pep, gtp=gtp, gdp=gdp, gas=co2)
# PMID 29449567 Data 2 row 3285, nondividing human hepatocytes.
# Apply mean half-life to active sites with local 10 min/T proxy.
loss = 0.693147 / (((169.529 + 227.284) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, loss * (1 * U), source="Balance unit imported PCK2."),
    degradation(active, loss, source="Whole-protein hepatocyte proxy."),
)
# At fixed PC supply vary GTP. Net PEP formation diverts one C4
# from citrate synthase to C3 plus CO2 and converts one GTP to GDP.
start: dict[Stock, Quantity] = {active: 1 * U, pep: 0 * U}


# PCK2 (UniProt Q16822, RHEA:10388) supplies the matrix pool read by MatrixPCK.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PCK2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
