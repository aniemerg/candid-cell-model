"""Two orders of deamination and hydrolysis connect dCTP to TYMS.

Compare dUMP supply and CMG incorporation with and without CDADC1.
Each completed route yields one ammonium and PPi per dUMP. Include
dUTP stalled before DUT alongside dCMP in pyrimidine accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dctp
from runs.contributions.l01_mthfr import dump
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l08_slc12a9 import released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class TriphosphateDeamination(Component):
    source = (
        "Q9BWV3 row 658207 and RHEA:22680. PMID 40324085 Fig. 1 human "
        "CDADC1 dCTP half-response 0.2 mM, Hill 1.22 approximated as 1. "
        "Assume 0.1 mM/U locally and 1/T per active site, without mapping "
        "3.5/s to model time. Omit weaker CTP and dCMP routes. Assume rapid "
        "nuclear exchange as in CMG, buffered water and protons, and "
        "dilute nuclear DUT (UniProt P33316) with unit conversion in 1 T."
    )
    enzyme: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    half = parameter(2 * U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # DUT P33316, human apparent Km 2.5 uM for dUTP, PMID 8631816.
    # Assume 10 micromolar per U for dutp. Retain the original low-substrate slope.
    apparent_dut_intermediate = parameter(0.25 * U, within=(1e-8, 100000))
    deaminate = cycle(
        rate=maximum * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, intermediate), form(1, ammonium)], publish_extent=True,
    )
    hydrolyze = cycle(
        rate=(turnover * hydrolase * intermediate)
                 * apparent_dut_intermediate / (apparent_dut_intermediate + intermediate),
        per_cycle=[move(1, intermediate, product), form(1, diphosphate)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_cdadc1_sites", U)
dut = cell.stock(nucleus, "active_dut_sites", U)
dutp = cell.stock(nucleus, "dutp", U)
route = TriphosphateDeamination(
    enzyme=active, hydrolase=dut, substrate=dctp, intermediate=dutp,
    product=dump, ammonium=released, diphosphate=ppi,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Assume unit steady CDADC1 assembly."),
    degradation(active, 0.1 / T, source="Borrow DCTPP1 illustrative 10 T lifetime."),
    synthesis(dut, 0.1 * U / T, source="Match DUT assembly to CDADC1 sites."),
    degradation(dut, 0.1 / T, source="Assume the same 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, dut: 1 * U, dutp: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_dut = measured_lifetime("DUT", dut)
parts = life_dut.renew(parts)
start.update(life_dut.start)
