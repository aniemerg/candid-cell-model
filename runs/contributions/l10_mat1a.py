"""Hold liver MAT1A site equivalents fixed across tetramer and dimer
inputs. Compare low and high methionine pulses for MARS1 competition
and SAM delivery. Count one methionine and one ATP per SAM, returning
all three phosphates as Pi and PPi. Assume rapid nuclear exchange,
buffered Mg, potassium and water. Omit interconversion on this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticMethionineActivation(Component):
    source = (
        "Q00266 RHEA:21080. Human hepatic forms PMC5695885. Borrow "
        "higher affinity and lower capacity of MAT I from rat liver "
        "(PMID 10873471). Assume tenfold midpoint and threefold "
        "turnover separation to expose crossover. Hold SAM effects "
        "fixed and borrow MAT2A ATP scale."
    )
    sites: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    activate = cycle(
        rate=turnover * sites * met / (midpoint + met) * atp / (1 * U + atp),
        per_cycle=[spend(1, met), spend(1, atp), form(1, sam), form(1, pi), form(1, ppi)],
        publish_extent=True,
    )


tetramer = cell.stock(cytosol, "mat_i_sites", U)
dimer = cell.stock(cytosol, "mat_iii_sites", U)
parts: tuple[Component, ...] = (
    HepaticMethionineActivation(sites=tetramer, met=met, atp=atp_c, sam=sam,
                                pi=phosphate_c, ppi=ppi).named("mat_i"),
    HepaticMethionineActivation(sites=dimer, met=met, atp=atp_c, sam=sam,
                                pi=phosphate_c, ppi=ppi, turnover=3 / T,
                                midpoint=5 * U).named("mat_iii"),
    *(part for enzyme in (tetramer, dimer) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional preassembled hepatic cohort."),
        degradation(enzyme, 0.05 / T, source="Assume 20 T lifetime like MAT2A."),
    )),
)
start: dict[Stock, Quantity] = {tetramer: 0 * U, dimer: 0 * U}
