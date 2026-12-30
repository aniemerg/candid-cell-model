"""Muscle-like CARNS1 side route. Compare KARS1 and carnosine
substrate availability at fixed lysine. Hydrolysis recovers both
amino acids, leaving the ATP cost of misligation. Water buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_carns1 as c
from runs.contributions.l05_kars1 import lys_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class DipeptideRepair(Component):
    source = (
        "PMID 24891507 Table 3 recombinant human PM20D2 beta-Ala-Lys "
        "Km 5.4 mM, Vmax 0.30 umol/min/mg and efficiency 46/M/s. "
        "Km times efficiency gives ~0.25/s. Borrow the numerical scale "
        "as 0.25/T with 1 mM/U locally, no global clock calibration. "
        "Use l11_carns1 donor competition in the dilute acceptor limit. "
        "Assume 1% relative lysine side activity at equal amino acid "
        "amounts. No second histidine flux."
    )
    ligase: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gaba: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    side = parameter(0.01 / (U * U * T), nonnegative=True)
    km = parameter(5.4 * U, within=(0.001, 1000))
    turnover = parameter(0.25 / T, nonnegative=True)
    ligate = cycle(rate=side * ligase * lysine * atp * beta / (beta + gaba + 1 * U),
                   per_cycle=[move(1, beta, peptide), spend(1, lysine), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    hydrolyze = cycle(rate=turnover * hydrolase * peptide / (km + peptide),
                      per_cycle=[move(1, peptide, beta), form(1, lysine)], publish_extent=True)


active = cell.stock(cytosol, "active_pm20d2", U)
peptide = cell.stock(cytosol, "beta_alanyl_lysine", U)
# PM20D2 (UniProt Q8IYS1, RHEA:59608) supplies the cytosol pool read by DipeptideRepair.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PM20D2", active, 0.1 * U / T,
    source='Assume one active unit like CARNS1.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    DipeptideRepair(ligase=c.enzyme, hydrolase=active, beta=c.beta, gaba=c.inside, lysine=lys_c,
                    peptide=peptide, atp=c.atp_c, adp=c.adp_c, pi=c.phosphate_c),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Match CARNS1 lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, peptide: 0 * U}
start.update(expression_birth.start)
