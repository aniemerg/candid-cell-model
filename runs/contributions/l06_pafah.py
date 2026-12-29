"""A closed pulse of alpha2 subunits and preassembled LIS1 dimers.

Compare equal 1 U PAF and 1 U alpha2 pulses with 0 and 0.5 U LIS1
dimers. Count two alpha2 per free or bound catalytic dimer. Each PAF
hydrolyzed adds one lyso-PAF and one acetate to the shared cytosol.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_acy1 import acetate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PAFHydrolase(Component):
    source = (
        "CPX-10328 Identifiers and Description, two P68402 and two "
        "P43034. PMID 10542206 bovine enzyme comparison supports "
        "stimulation of the active alpha2 homodimer by beta. Assume "
        "a threefold enhancement, buffered water, 1/T initial monomer "
        "loss at 1 U alpha2 and 1/T capture at 0.5 U LIS1 dimers. "
        "Neglect protein replacement and dimer breakup during the pulse."
    )
    alpha2: Stock = reads_amount(U)
    beta_pair: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acetate: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5 / (U * T), nonnegative=True)
    enhanced = parameter(1.5 / (U * T), nonnegative=True)
    dimerize = cycle(rate=pairing * alpha2 * alpha2,
                     per_cycle=[spend(2, alpha2), form(1, catalytic)])
    assemble = cycle(rate=recruitment * catalytic * beta_pair,
                     per_cycle=[spend(1, catalytic), spend(1, beta_pair), form(1, assembled)])
    separate = cycle(rate=release * assembled,
                     per_cycle=[spend(1, assembled), form(1, catalytic), form(1, beta_pair)])
    hydrolyze = cycle(
        rate=(basal * catalytic + enhanced * assembled) * substrate,
        per_cycle=[spend(1, substrate), form(1, lyso), form(1, acetate)],
        publish_extent=True,
    )


alpha2 = cell.stock(cytosol, "free_pafah1b2", U)
beta_pair = cell.stock(cytosol, "free_lis1_dimers", U)
dimer = cell.stock(cytosol, "pafah_alpha2_dimer", U)
tetramer = cell.stock(cytosol, "cpx_10328", U)
paf = cell.stock(cytosol, "paf", U)
lyso = cell.stock(cytosol, "lyso_paf", U)
reaction = PAFHydrolase(
    alpha2=alpha2, beta_pair=beta_pair, catalytic=dimer, assembled=tetramer,
    substrate=paf, lyso=lyso, acetate=acetate,
)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {
    alpha2: 0 * U, beta_pair: 0 * U, dimer: 0 * U, tetramer: 0 * U, paf: 0 * U, lyso: 0 * U,
}
