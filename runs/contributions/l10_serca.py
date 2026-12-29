"""Optional cardiac recovery after a calcium pulse in l01_cardiac.

Compare equal PLN subunit totals partitioned differently at pulse onset.
Free Ca + thin-filament-bound Ca + stored Ca counts the complete pulse here.
Index the SR membrane and its distinct lumenal reservoir under cytosol.
Ignore SR release, counter-ion transport, leak and phosphorylation. Assumed
initial amounts and timescales, no prediction of cardiac relaxation time.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import IonAccess, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PLNAssembly(Component):
    source = (
        "R03 CPX-51 P26678(5), ECO:0000353. Closed regulatory cohort during "
        "recovery. Aggregate sequential assembly as first order in monomer "
        "equivalents. At 1 U monomer and 1 U pentamer exchange 0.25 U of "
        "subunits per T each way. Neglect synthesis and loss over this pulse."
    )
    single: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    association = parameter(0.25 / T, nonnegative=True)
    dissociation = parameter(0.05 / T, nonnegative=True)
    assemble = cycle(rate=association * single / 5, per_cycle=[spend(5, single), form(1, five)])
    release = cycle(rate=dissociation * five, per_cycle=[spend(1, five), form(5, single)])


class CalciumRecovery(Component):
    source = (
        "R03 CPX-51 Description and PMID 25562800, cardiomyocyte and HEK293 "
        "phosphorylation study. Model direct inhibition by unphosphorylated "
        "monomers only. Pentamer competition for kinase is out of scope. "
        "PMID 9837953 mouse heart results caution against translating this "
        "partition directly to relaxation. Use ideal SERCA2a coupling (human "
        "ATP2A2 P16615 UniProt catalytic activity), two Ca per ATP. Assume "
        "Hill slope two, constant Vmax at fixed ATP and active pump, and a "
        "linear shift doubling Ca half-activation from 0.5 U at 1 U monomer."
    )
    active: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(0.4 / (U * T), nonnegative=True)
    shift = parameter(0.5, nonnegative=True)
    uptake = cycle(
        rate=turnover * active * atp * free * free / (
            free * free + (shift * inhibitor + 0.5 * U) * (shift * inhibitor + 0.5 * U)
        ),
        per_cycle=[spend(2, free), form(2, stored), spend(1, atp), form(1, adp), form(1, pi)],
        publish_extent=True,
    )


monomer = cell.stock(cytosol, "sr_pln_monomer", U)
pentamer = cell.stock(cytosol, "sr_pln_pentamer", U)
serca = cell.stock(cytosol, "sr_active_serca2a", U)
stored = cell.stock(cytosol, "sr_lumen_pulse_calcium", U)
assembly = PLNAssembly(single=monomer, five=pentamer)
pump = CalciumRecovery(
    active=serca, inhibitor=monomer, free=calcium, stored=stored, atp=atp_c, adp=adp_c, pi=phosphate_c,
)
access = IonAccess(ion=calcium).named("exchangeable_calcium_access")
supply = synthesis(serca, 0.02 * U / T, source="Assume slow production and SR insertion.")
loss = degradation(serca, 0.02 / T, source="Assume 50 T lifetime, long relative to uptake.")
parts: tuple[Component, ...] = (assembly, pump, access, supply, loss)
# Only newly recaptured Ca is counted. No pulse unless l01_cardiac.calcium is supplied.
start: dict[Stock, Quantity] = {monomer: 1 * U, pentamer: 1 * U, serca: 1 * U, stored: 0 * U}
