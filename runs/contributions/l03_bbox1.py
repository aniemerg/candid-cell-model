"""Carnitine supply for a finite C16 shuttle pulse.

R03 O75936 75806/75808 (IDA) and RHEA:24028. Choose a cytosolic
pool (75818, IEA), buffering oxygen and Fe(II) availability. Follow
the exchange mode described in https://pmc.ncbi.nlm.nih.gov/articles/PMC8066319/
for SLC25A20. Assume rapid equilibration across the outer membrane and
stable CPT enzymes over 4 T. The SLC25A20 module adds carrier turnover
and C16 oxidation. Omit reverse reactions. Matrix CoA also supplies PDC.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_naa80 import coa as cyt_coa
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarnitineFormation(Component):
    source = "O75936. Assume unsaturated turnover comparable to citrate synthesis at unit pools."
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    carnitine: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    make = cycle(
        rate=activity * enzyme * precursor * keto,
        per_cycle=[spend(1, precursor), spend(1, keto), form(1, carnitine),
                   form(1, succinate), form(1, gas)], publish_extent=True,
    )


class CarnitineShuttle(Component):
    source = (
        "SLC25A20 exchange coupled to CPT1 and CPT2. Assume three similar "
        "encounter times at unit pools and a shared 2/T CoA turnover limit."
    )
    # Q92523, RHEA:12661, PMID 9344464. For heart or skeletal
    # muscle use muscle_fraction=1. Keep a single closed CPT1 cohort
    # over the pulse including ACC2-inhibited carrier. Assume matched
    # inhibition across fractions so free sites retain the same ratio.
    # Human recombinant CPT1B carnitine Km 666 micromolar becomes
    # 0.666 U at 1 mM per U. No conversion of 1.3 nmol/min/mg to
    # cellular activity. Match the old rate at 1 U of both substrates
    # and keep dilute palmitoyl-CoA dependence at the cytosolic face.
    cpt1: Stock = reads_amount(U)
    cpt2: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    ester_c: Stock = reads_amount(U)
    ester_m: Stock = reads_amount(U)
    acyl_c: Stock = reads_amount(U)
    acyl_m: Stock = reads_amount(U)
    free_c: Stock = reads_amount(U)
    free_m: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free_m, capacity=ceiling * free_m, grant=proportional)
    # The cytosolic palmitoyl-CoA this cohort loads onto carnitine is spent by
    # many other components as well: AWAT2's retinoid and acylglycerol arms
    # (l11_awat2, l10_awat2_cis, l10_awat2_mag), the thioesterases and the
    # palmitoyl transferases among them. It is declared here, so its one
    # allocation policy belongs here, on the same synthetic 2/T ceiling and
    # proportional grant as the matrix CoA above.
    cytosolic_acyl_access = share(acyl_c, capacity=ceiling * acyl_c, grant=proportional)
    muscle_fraction = parameter(0.0, within=(0, 1))
    carnitine_half = parameter(0.666 * U, within=(0.001, 1000))
    _muscle = muscle_fraction * (carnitine_half + 1 * U) / (carnitine_half + outer)
    load = cycle(
        rate=rate * cpt1 * outer * acyl_c * (1 - muscle_fraction + _muscle),
        per_cycle=[spend(1, outer), spend(1, acyl_c), form(1, ester_c), form(1, free_c)], publish_extent=True,
    )
    exchange = cycle(
        rate=rate * carrier * ester_c * inner,
        per_cycle=[spend(1, ester_c), spend(1, inner), form(1, ester_m), form(1, outer)],
        publish_extent=True,
    )
    unload = cycle(
        rate=rate * cpt2 * ester_m * free_m,
        per_cycle=[spend(1, ester_m), spend(1, free_m), form(1, acyl_m), form(1, inner)],
    )


active = cell.stock(cytosol, "active_bbox1", U)
precursor = cell.stock(cytosol, "gamma_butyrobetaine", U)
keto = cell.stock(cytosol, "alpha_ketoglutarate", U)
succinate = cell.stock(cytosol, "succinate", U)
gas = cell.stock(cytosol, "co2", U)
carnitine = cell.stock(cytosol, "carnitine", U)
inner = cell.stock(matrix, "carnitine", U)
ester_c = cell.stock(cytosol, "palmitoylcarnitine", U)
ester_m = cell.stock(matrix, "palmitoylcarnitine", U)
acyl_c = cell.stock(cytosol, "palmitoyl_coa", U)
acyl_m = cell.stock(matrix, "palmitoyl_coa", U)
cpt1 = cell.stock(cytosol, "active_cpt1", U)
cpt2 = cell.stock(matrix, "active_cpt2", U)
carrier = cell.stock(matrix, "active_slc25a20", U)
formation = CarnitineFormation(enzyme=active, precursor=precursor, keto=keto, carnitine=carnitine,
                              succinate=succinate, gas=gas)
shuttle = CarnitineShuttle(cpt1=cpt1, cpt2=cpt2, carrier=carrier, outer=carnitine, inner=inner,
                          ester_c=ester_c, ester_m=ester_m, acyl_c=acyl_c, acyl_m=acyl_m,
                          free_c=cyt_coa, free_m=coa)
supply = synthesis(active, 0.05 * U / T, source="Assume steady cytosolic delivery.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative 20 T lifetime from PDK4.")
# The cytosolic CO2 declared here is hydrated by CA1 in l06_ca1 and the
# CA3 cohort of l01_ca3, and l08b_rhag_co2 can now carry it back out on
# RHAG. Its one allocation policy therefore belongs here, with the
# declaration, on the shared 2/T proportional ceiling.
parts: tuple[Component, ...] = (
    formation, shuttle, supply, loss, Access(pool=gas).named("cytosolic_co2_access"),
)
# Synthetic matched inputs. One pre-existing matrix counter-substrate unit.
start: dict[Stock, Quantity] = {
    active: 1 * U, precursor: 1 * U, keto: 1 * U, succinate: 0 * U, gas: 0 * U,
    carnitine: 0 * U, inner: 1 * U, ester_c: 0 * U, ester_m: 0 * U,
    acyl_c: 1 * U, acyl_m: 0 * U, cpt1: 1 * U, cpt2: 1 * U, carrier: 1 * U,
}
