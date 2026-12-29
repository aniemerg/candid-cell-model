"""Optional early erythroid cohort with separate heme and message pulses.

R03 CPX-2928 Identifiers and Complex properties, two zeta, two epsilon,
four heme b. Assume persistent messages and immediate chain availability.
Supply matched HBZ and HBE1 messages to shared translation, then vary
heme delivery independently. Free heme excludes prosthetic groups
already committed to other enzymes. Oxygen binding is outside this model.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlobinPair(Component):
    source = (
        "Pool folding, heme capture and chain pairing into an irreversible "
        "step. Approximate linear dependence on heme and either chain, "
        "giving 1 U/T at unit chains and stoichiometric heme."
    )
    zeta: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    pair = cycle(
        rate=association * zeta * partner * heme,
        per_cycle=[spend(1, zeta), spend(1, partner), spend(2, heme), form(1, dimer)],
        publish_extent=True,
    )


class GowerAssembly(Component):
    source = (
        "Manning et al. Protein Sci 2007 Fig 3A, human Gower-1 gel filtration "
        "at pH 7.5, tetramer-dimer Kd 2.14 micromolar. "
        "https://lab.rockefeller.edu/chait/pdf/07/07_manning_prot-sci.pdf "
        "Assume 1 U corresponds to 1 micromolar locally for this ratio "
        "and choose synthetic association 1/(U T). Both dimers retain heme."
    )
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    kd = parameter(2.14 * U, nonnegative=True)
    join = cycle(rate=association * dimer * dimer,
                 per_cycle=[spend(2, dimer), form(1, tetramer)])
    separate = cycle(rate=association * kd * tetramer,
                     per_cycle=[spend(1, tetramer), form(2, dimer)])


zeta_message = cell.stock(cytosol, "hbz_mrna", U)
epsilon_message = cell.stock(cytosol, "hbe1_mrna", U)
zeta_engaged = cell.stock(cytosol, "hbz_ribosomes", U)
epsilon_engaged = cell.stock(cytosol, "hbe1_ribosomes", U)
zeta = cell.stock(cytosol, "free_zeta_globin", U)
epsilon = cell.stock(cytosol, "free_epsilon_globin", U)
heme = cell.stock(cytosol, "available_heme_b", U)
dimer = cell.stock(cytosol, "gower1_dimer", U)
tetramer = cell.stock(cytosol, "gower1_tetramer", U)
hbz = tr.Translation(message=zeta_message, free=tr.free, engaged=zeta_engaged,
                     product=zeta).named("translate_hbz")
hbe1 = tr.Translation(message=epsilon_message, free=tr.free, engaged=epsilon_engaged,
                      product=epsilon).named("translate_hbe1")
pairing = GlobinPair(zeta=zeta, partner=epsilon, heme=heme, dimer=dimer).named("gower1_pair")
assembly = GowerAssembly(dimer=dimer, tetramer=tetramer)
parts: tuple[Component, ...] = (
    hbz, hbe1, pairing, assembly,
    # Globin assembly here, the b5 maturation of l03_cyb5a and the other
    # readers of this pool draw on it; FLVCR1-2 in l03_flvcr1 fills it.
    Access(pool=heme).named("l03b_available_heme_b_access"),
)
# No erythroid tracer until supplied. Count 2 hemes per dimer and 4 per tetramer.
start: dict[Stock, Quantity] = {
    zeta_message: 0 * U, epsilon_message: 0 * U, zeta_engaged: 0 * U, epsilon_engaged: 0 * U,
    zeta: 0 * U, epsilon: 0 * U, heme: 0 * U, dimer: 0 * U, tetramer: 0 * U,
}
