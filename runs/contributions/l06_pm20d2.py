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
from runs.oligomerization import homomer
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
# Human PM20D2, UniProtKB Q8IYS1, RHEA:59608.
# PDB 7YH4 biological assembly 1 is an author-assigned 4-mer.
# Keep the original delivery route and mature start. Count one competent
# site per assembled chain. Assembly order and all rate scales are assumed.
pm20d2_assembly = homomer(
    "PM20D2", cytosol, active, ((1, 1, 2), (2, 2, 4)), particles=False,
    association=0.5 / (U * T), dissociation=0.05 / T,
    occupancy=2 / U, loss=0.025 / T,
    source="PDB 7YH4 biological assembly 1 is an author-assigned 4-mer. Precursor turnover is assumed.",
)
expression_birth = expression_sources.supply(
    "PM20D2", pm20d2_assembly.chain, 0.1 * U / T,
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
parts = (*parts, *pm20d2_assembly.parts)
start.update(pm20d2_assembly.start)
