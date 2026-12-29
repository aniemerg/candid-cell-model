"""P22557 RHEA:12921. PMID 32499479, human mitochondrial ALAS2
structural and kinetic study. Use apparent 31 micromolar succinyl-CoA
Km as a sensitivity scale. Leave glycine half response illustrative
because the catalog 11.8 micromolar unit is unresolved here. Count
PLP-loaded sites in active dimers. Select an erythroid precursor with
mitochondria, keeping endogenous ALA distinct from the TSPO2 tracer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_aadat import glycine
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l10_idh3 import co2
from runs.contributions.l10_propionyl import succinyl
from runs.contributions.l11_tspo2 import alad, AlaCondensation
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ErythroidALA(Component):
    source = (
        "At 100 micromolar/U succinyl-CoA use 0.31 U. Assume unit "
        "glycine half response and 1/T maximum turnover for competition "
        "with SUCLA2. Pool transport across both membranes as 1 T "
        "transit under permissive conditions. No specific carrier "
        "assignment. Buffer protons and exclude mixed tracer pulses."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    made: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    half = parameter(0.31 * U, nonnegative=True)
    gly_half = parameter(1 * U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    condense = cycle(
        rate=turnover * enzyme * donor / (half + donor) * amino / (gly_half + amino),
        per_cycle=[spend(1, donor), spend(1, amino), form(1, free), form(1, gas), form(1, made)],
        publish_extent=True,
    )
    export = flow(source=made, target=available, rate=transit * made, publish_total=True)


active = cell.stock(matrix, "active_plp_alas2", U)
made = cell.stock(matrix, "aminolevulinate", U)
available = cell.stock(cytosol, "aminolevulinate", U)
pbg = cell.stock(cytosol, "porphobilinogen", U)
route = ErythroidALA(enzyme=active, donor=succinyl, amino=glycine, free=coa, gas=co2,
                     made=made, available=available)
conversion = AlaCondensation(enzyme=alad, ala=available, pbg=pbg).named("endogenous_alad")
parts: tuple[Component, ...] = (
    route, conversion,
    synthesis(active, 0 * U / T, source="Conditional erythroid ALAS2 delivery."),
    degradation(active, 0.1 / T, source="Borrow ALAD 10 T mean lifetime."),
)
# At fixed SHMT2 and MMUT input compare unit ALAS2 to absent.
# Matrix + cytosolic ALA + twice PBG equals glycine consumed here.
start: dict[Stock, Quantity] = {active: 0 * U, made: 0 * U, available: 0 * U, pbg: 0 * U}
