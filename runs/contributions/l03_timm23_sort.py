"""Reactome R-HSA-1299487 and R-HSA-1299482 infer lateral sorting
from yeast TIM23. PMID 23260140 and R-HSA-9865412 support human
TIMM21-dependent connection of COX4 to MITRAC. Apply the inferred
sorting route to COX4I1. This additional pulse does not replace the
ongoing supply of complete sets in l10_complex_iv.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_trmt61b import protein as co1, protein2 as co2, protein4 as co3
from runs.contributions.l10_complex_iv import precursor
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SortEntry(Component):
    source = (
        "Track IMS-facing cargo and inner membrane under matrix. "
        "Assume one COX4I1 per preassembled SORT slot, separate from "
        "the PAM pool, with permissive potential. Assume one T each for capture, "
        "insertion and handoff, faster than 5 T PET100 maturation."
    )
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    completion = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * cargo * free,
                    per_cycle=[spend(1, cargo), spend(1, free), form(1, bound)])
    lateral = cycle(rate=release * processed,
                    per_cycle=[spend(1, processed), form(1, inserted), form(1, free)])
    match = cycle(rate=completion * inserted * partners,
                  per_cycle=[spend(1, inserted), spend(1, partners), form(1, matched)],
                  publish_extent=True)


class SortingCleavage(Component):
    source = (
        "R-HSA-1299482 places cleavage before lateral release. PMC2373553 "
        "discusses MPP processing of COX IV presequence reporters. Assume "
        "the matrix PMPCA-PMPCB heterodimer cuts one presequence from "
        "this human client while it occupies SORT. Water and catalytic "
        "metal buffered. At unit enzyme match the insertion timescale."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * enzyme * client,
                per_cycle=[spend(1, client), form(1, processed), form(1, leader)],
                publish_extent=True)


mpp = cell.stock(matrix, "active_pmpca_pmpcb", U)
processed = cell.stock(matrix, "timm23_sort_processed_cox4i1", U)
leader = cell.stock(matrix, "released_cox4i1_presequence", U)
free, cargo, bound, inserted, partners = (
    cell.stock(matrix, name, U) for name in (
        "free_timm23_sort", "ims_cox4i1", "timm23_sort_cox4i1",
        "inner_membrane_cox4i1", "complex_iv_sets_lacking_cox4i1",
    )
)
cleavage = SortingCleavage(enzyme=mpp, client=bound, processed=processed, leader=leader)
route = SortEntry(free=free, cargo=cargo, bound=bound, processed=processed, inserted=inserted,
                  partners=partners, matched=precursor)


class OxidaseModules(Component):
    source = (
        "Human modular complex IV assembly, Cell Reports 2017 "
        "S2211124717300992. Assume an extra finite set of imported "
        "partners including COX5A, excluding COX5B, COX6C, COX7B, COX7C, COX8A and CO2 copper. "
        "Reserve one newly made copy of each mitochondrial subunit. "
        "Assume 1 T per step at unit inputs like COX4 sorting and "
        "allow two competing insertion exits per T. Only downstream "
        "l10_complex_iv performs P00395 RHEA:11436, four cytochrome c "
        "oxidations and four pumped equivalents per oxygen."
    )
    inserted: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    co1: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    co3: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    reserve = parameter(1 / (U * U * T), nonnegative=True)
    join = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(inserted, capacity=limit * inserted, grant=proportional)
    initiate = cycle(
        rate=reserve * inserted * partners * co1,
        per_cycle=[spend(1, inserted), spend(1, partners), spend(1, co1), form(1, first)],
        publish_extent=True,
    )
    add_second = cycle(rate=join * first * co2,
                       per_cycle=[spend(1, first), spend(1, co2), form(1, second)])
    complete = cycle(rate=join * second * co3,
                     per_cycle=[spend(1, second), spend(1, co3), form(1, matched)],
                     publish_extent=True)


extra = cell.stock(matrix, "complex_iv_accessories_except_cox4i1", U)
first = cell.stock(matrix, "complex_iv_co1_cox4i1_module", U)
second = cell.stock(matrix, "complex_iv_before_co3", U)


class Co2Maturation(Component):
    source = (
        "P00403, human COX18 transient insertase study JBC "
        "S0021925820418770. COX20 protects new CO2 during tail "
        "translocation. PMID 28330871 motivates transient association. "
        "Assume one COX18 per protected chain and SCO1/SCO2/COA6 "
        "delivery from a finite IMS-facing copper reserve. Count "
        "two Cu per CuA. Assume COX20 returns upon maturation and "
        "all steps take 1 T at unit inputs, with bound COX20 protected."
    )
    client: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    insertase: Stock = reads_amount(U)
    translocating: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    copper: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(chaperone, capacity=ceiling * chaperone, grant=proportional)
    capture = cycle(rate=recruit * client * chaperone,
                    per_cycle=[spend(1, client), spend(1, chaperone), form(1, bound)])
    passage = parameter(1 / T, nonnegative=True)
    available = share(insertase, capacity=ceiling * insertase, grant=proportional)
    dock = cycle(rate=insertion * bound * insertase,
                 per_cycle=[spend(1, bound), spend(1, insertase), form(1, translocating)])
    orient = cycle(rate=passage * translocating,
                   per_cycle=[spend(1, translocating), form(1, exposed), form(1, insertase)],
                   publish_extent=True)
    mature = cycle(
        rate=loading * exposed * copper * copper,
        per_cycle=[spend(1, exposed), spend(2, copper), form(1, competent), form(1, chaperone)],
        publish_extent=True,
    )


cox20, cox18, protected, exposed, copper, competent = (
    cell.stock(matrix, name, U) for name in (
        "free_cox20", "active_cox18", "cox20_nascent_co2", "cox20_oriented_co2",
        "ims_copper_for_cua", "mt_co2_with_cua",
    )
)
# Include this intermediate once in each COX18, COX20 and CO2
# balance. At low insertase compare exposure before copper use.
passing = cell.stock(matrix, "cox18_cox20_translocating_co2", U)
cua_loaded = cell.stock(matrix, "mt_co2_cua_before_cox6c", U)
maturation = Co2Maturation(translocating=passing, client=co2, chaperone=cox20, insertase=cox18, bound=protected,
                           exposed=exposed, copper=copper, competent=cua_loaded)


class Co3Module(Component):
    source = (
        "Human complex IV, Mol Cell Proteomics S1535947620349781. "
        "HIGD2A supports COX3 module biogenesis. Assume one transient "
        "assembly site per newly translated CO3 and protection while "
        "bound. Before capture, permit orphan loss at the mature "
        "oxidase retirement rate. Choose 1 T capture and handoff "
        "at unit factor, with paired exits capped at 2/T."
    )
    factor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=limit * factor, grant=proportional)
    exits = share(client, capacity=limit * client, grant=proportional)
    protect = cycle(rate=recruitment * client * factor,
                    per_cycle=[spend(1, client), spend(1, factor), form(1, protected)])
    release = cycle(rate=handoff * protected,
                    per_cycle=[spend(1, protected), form(1, ready)],
                    publish_extent=True)


higd2a = cell.stock(matrix, "available_higd2a", U)
occupied = cell.stock(matrix, "higd2a_occupied_co3", U)
ready3 = cell.stock(matrix, "mt_co3_ready_for_assembly", U)
# Retain HIGD2A on ready3 and the joined intermediate until COXFA4
# exchange. Exclude COXFA4 from the bundled accessory cohort.
late_iv = cell.stock(matrix, "higd2a_bound_late_iv", U)
# COX6A1 is supplied separately from the accessory pool.
before_6a = cell.stock(matrix, "higd2a_co3_before_cox6a", U)
third = Co3Module(factor=higd2a, client=co3, protected=occupied, ready=before_6a)
# COX6B1 is explicit on the IMS face, outside the accessory set.
with_6b = cell.stock(matrix, "higd2a_co3_with_cox6b1", U)
modules = OxidaseModules(inserted=inserted, partners=extra, co1=co1, co2=competent, co3=with_6b,
                         first=first, second=second, matched=late_iv)
parts: tuple[Component, ...] = (
    route, cleavage, modules, maturation, third,
    degradation(co3, 0.2 / T, source="Assume 5 T mean orphan lifetime before HIGD2A capture."),
    degradation(mpp, 0.05 / T, source="Keep 20 T free MPP lifetime. Pair subunits in l03_pmpca."),
    *(part for e in (cox20, cox18, higd2a) for part in (
        synthesis(e, 0.05 * U / T, source="Assume delivery maintains unit free assembly factor."),
        degradation(e, 0.05 / T, source="Borrow HSPA9 20 T lifetime."),
    )),
)
# Count COX4 in cargo, bound, processed, inserted, first, second and both
# cumulative completion extents. Free + bound + processed counts SORT.
start: dict[Stock, Quantity] = {
    mpp: 1 * U, processed: 0 * U, leader: 0 * U,
    free: 1 * U, cargo: 0 * U, bound: 0 * U, inserted: 0 * U, partners: 0 * U,
    extra: 0 * U, first: 0 * U, second: 0 * U,
    cox20: 1 * U, cox18: 1 * U, passing: 0 * U, protected: 0 * U, exposed: 0 * U,
    copper: 2 * U, cua_loaded: 0 * U, competent: 0 * U, higd2a: 1 * U, occupied: 0 * U, before_6a: 0 * U, ready3: 0 * U, with_6b: 0 * U, late_iv: 0 * U,
}
