"""Compare a 2,4-dienoyl pulse with the existing ACOX1 route.

Only the latter directly produces peroxide. Both supply peroxisomal
trans-2 substrate for hydration. Count one acyl-CoA throughout each
route. Keep NADPH and NADP separate from matrix and cytosolic cofactors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_catalase import peroxisome, enoyl
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class DieneReduction(Component):
    source = (
        "Q9NUI1 row 714235 IDA and EC 1.3.1.124 human DECR2. Resolve "
        "the mammalian trans-3 product before isomerization. Assume one "
        "NADPH per diene, proton implicit, 1/T at unit cofactor and "
        "enzyme. Restrict to compatible acyl chains, no length resolution."
    )
    enzyme: Stock = reads_amount(U)
    diene: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * diene * donor,
                   per_cycle=[spend(1, diene), spend(1, donor), form(1, intermediate), form(1, spent)],
                   publish_extent=True)


class EnoylProcessing(Component):
    source = (
        "EC 5.3.3.8 delta-3 to delta-2 isomerization and EC 4.2.1.119 "
        "peroxisomal D-specific hydration. Pool peroxisomal isomerases. "
        "Assume forward processing over this pulse with water buffered "
        "and 1 T per stage at unit enzyme, matching the reduction scale."
    )
    isomerase: Stock = reads_amount(U)
    hydratase: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    common: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    conversion = parameter(1 / (U * T), nonnegative=True)
    hydration = parameter(1 / (U * T), nonnegative=True)
    isomerize = flow(source=intermediate, target=common, rate=conversion * isomerase * intermediate)
    hydrate = flow(source=common, target=hydroxy, rate=hydration * hydratase * common, publish_total=True)


decr2 = cell.stock(peroxisome, "active_decr2", U)
isomerase = cell.stock(peroxisome, "active_delta3_isomerase", U)
hydratase = cell.stock(peroxisome, "active_d_hydratase", U)
diene = cell.stock(peroxisome, "dienoyl_2_4_coa", U)
trans3 = cell.stock(peroxisome, "trans_3_enoyl_coa", U)
hydroxy = cell.stock(peroxisome, "d_3_hydroxyacyl_coa", U)
nadph = cell.stock(peroxisome, "nadph", U)
nadp = cell.stock(peroxisome, "nadp", U)
reduction = DieneReduction(enzyme=decr2, diene=diene, donor=nadph, spent=nadp, intermediate=trans3)
processing = EnoylProcessing(isomerase=isomerase, hydratase=hydratase, intermediate=trans3,
                             common=enoyl, hydroxy=hydroxy)
parts: tuple[Component, ...] = (
    reduction, processing,
    *(rule for catalyst in (decr2, isomerase, hydratase) for rule in (
        synthesis(catalyst, 0.05 * U / T, source="Assume active supply balancing 1 U."),
        degradation(catalyst, 0.05 / T, source="Assume slow retirement over 20 T."),
    )),
)
start: dict[Stock, Quantity] = {
    decr2: 1 * U, isomerase: 1 * U, hydratase: 1 * U, diene: 0 * U,
    trans3: 0 * U, hydroxy: 0 * U, nadph: 1 * U, nadp: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=isomerase).named("bl_l01_decr2_isomerase_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_decr2 = measured_lifetime("DECR2", decr2)
parts = life_decr2.renew(parts)
start.update(life_decr2.start)
