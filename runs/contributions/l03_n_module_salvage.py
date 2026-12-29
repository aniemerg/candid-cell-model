"""CORUM-2948. Worn complex I gets a new NADH module instead of being remade.

CORUM-2948 (PMID 17438127, Lazarou 2007, human mitochondria, abstract
read) is an assembly intermediate holding the NADH-module subunits
NDUFV1, V2, V3, S1, S4 and S6. The paper describes two routes into the
holoenzyme: de novo assembly, and exchange of subunits in existing
complex I for newly imported ones. De novo assembly is already
followed in the l03_nduf and l03_mtnd modules. This is the exchange.

PMID 32242014 (Szczepanowska 2020, abstract read; mouse and cell work
as recalled, borrowed for the human cell) finds that the NADH-oxidizing
N module turns over faster than, and largely independently of, the
rest of complex I. Matrix ClpXP selectively removes and degrades the
damaged subunits. The damage is ascribed to attrition by the module's
own constant activity.

So wear here follows NADH oxidation by l10_complex_i. A worn enzyme
does not oxidize NADH, pump or leak electrons. A ClpXP ring and barrel
capture it, spend matrix ATP, destroy the N module and leave the
membrane and Q arms intact. The stripped enzyme takes one spare N
module and works again. Forms with and without NDUFA7 stay separate.

Spare modules have two sources: an effective background import, as for
the background partner sets of l10_complex_i, and assembly from the
cofactor-loaded NDUFV1, V2 and S1 of the explicit cohorts. The second
competes with new complex I for the same three subunits and hence for
the shared iron-sulfur clusters.

Another component sees NADH oxidation, Q reduction and proton drive
fall when ClpXP is busy with ALAS1, TFAM or ATP5F1B, when matrix ATP is
low, or when loaded subunits run short. Worn enzymes in turn hold rings
away from ALAS2 maturation. Each destroyed module counts its three
large chains; their cofactors leave with the fragments and the iron is
not returned. Arms are conserved across working, worn, held and
stripped states less retirement. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_clpx import active as clpx
from runs.contributions.l03_alas1 import clpp
from runs.contributions.l03_ndufs1 import loaded as s1
from runs.contributions.l03_ndufv1 import loaded as v1
from runs.contributions.l03_ndufv2 import holo as v2
from runs.contributions.l03_oxidation import nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_complex_i import core, stable
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate, ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NModuleExchange(Component):
    source = (
        "PMID 32242014 gives the protease, the selectivity and wear by "
        "activity, no rate used here. Assumed: one inactivation per 50 "
        "turnovers, written on the NADH and Q dependence of "
        "l10_complex_i (a real enzyme lasts far more turnovers; the U "
        "and T scale compresses this). Capture 1/(U U T) and 1 T "
        "unproductive release at unit ring and barrel, processing 1/T "
        "with the 1 U ATP midpoint of l03_clpxp_beta. Three ATP per "
        "module, one per large chain, is a lower bound. Refit 1/(U T), "
        "as for other complex I joins."
    )
    enzyme: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    worn: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    barrel: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    attrition = parameter(0.02 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    refitting = parameter(1 / (U * T), nonnegative=True)
    wear = cycle(rate=attrition * enzyme * reduced * q,
                 per_cycle=[move(1, enzyme, worn)], publish_extent=True)
    capture = cycle(rate=binding * ring * barrel * worn,
                    per_cycle=[spend(1, ring), spend(1, barrel), move(1, worn, held)])
    retry = cycle(rate=release * held,
                  per_cycle=[form(1, ring), form(1, barrel), move(1, held, worn)])
    strip = cycle(rate=turnover * held * atp / (1 * U + atp),
                  per_cycle=[form(1, ring), form(1, barrel), move(1, held, stripped),
                             form(3, fragments), move(3, atp, adp), form(3, pi)],
                  publish_extent=True)
    refit = cycle(rate=refitting * spare * stripped,
                  per_cycle=[spend(1, spare), move(1, stripped, enzyme)], publish_extent=True)


class SpareModule(Component):
    source = (
        "Assumed. One cofactor-loaded NDUFV1, NDUFV2 and NDUFS1 per "
        "module at 1/(U U T), the constant of the three-body join in "
        "l03_ndufs2. V3, S4, S6, A2 and A12 are taken as sufficient."
    )
    v1: Stock = reads_amount(U)
    v2: Stock = reads_amount(U)
    s1: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    joining = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(rate=joining * v1 * v2 * s1,
                 per_cycle=[spend(1, v1), spend(1, v2), spend(1, s1), form(1, spare)],
                 publish_extent=True)


spare, fragments = (
    cell.stock(matrix, name, U) for name in ("spare_complex_i_n_module", "digested_n_module_large_chains")
)
worn, held, stripped = (
    cell.stock(matrix, name + "_complex_i_without_a7", U) for name in ("worn", "clpxp_bound_worn", "n_module_free")
)
worn_a7, held_a7, stripped_a7 = (
    cell.stock(matrix, name + "_complex_i_with_a7", U) for name in ("worn", "clpxp_bound_worn", "n_module_free")
)


def exchange(enzyme, damaged, bound, bare):
    return NModuleExchange(enzyme=enzyme, reduced=nadh, q=ubiquinone, worn=damaged, ring=clpx,
                           barrel=clpp, held=bound, stripped=bare, fragments=fragments,
                           spare=spare, atp=atp_m, adp=adp_m, pi=phosphate)


# Inactive arms retire at the hazard l10_complex_i uses for the same form.
parts: tuple[Component, ...] = (
    exchange(core, worn, held, stripped).named("l03b_n_module_exchange_without_a7"),
    exchange(stable, worn_a7, held_a7, stripped_a7).named("l03b_n_module_exchange_with_a7"),
    SpareModule(v1=v1, v2=v2, s1=s1, spare=spare).named("l03b_spare_n_module_assembly"),
    Access(pool=spare).named("l03b_spare_n_module_access"),
    Access(pool=worn).named("l03b_worn_complex_i_access"),
    Access(pool=worn_a7).named("l03b_worn_complex_i_a7_access"),
    Access(pool=stripped).named("l03b_stripped_complex_i_access"),
    Access(pool=stripped_a7).named("l03b_stripped_complex_i_a7_access"),
    synthesis(spare, 0.05 * U / T, source="Assume background import of finished modules, 1 U at rest without demand."),
    degradation(spare, 0.05 / T, source="Borrow the 20 T lifetime of unassembled matrix proteins."),
    degradation(worn, 0.2 / T, source="As the working form without NDUFA7."),
    degradation(stripped, 0.2 / T, source="As the working form without NDUFA7."),
    degradation(worn_a7, 0.1 / T, source="As the working form with NDUFA7."),
    degradation(stripped_a7, 0.1 / T, source="As the working form with NDUFA7."),
)
# Illustrative: lower free CLPP or matrix ATP at fixed NADH and follow
# worn enzyme, NADH oxidation and ALAS1 clearance.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (worn, held, stripped, worn_a7, held_a7, stripped_a7, fragments)
}
start[spare] = 1 * U
