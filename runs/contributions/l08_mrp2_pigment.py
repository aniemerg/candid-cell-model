"""MAR01895. Route ER product through the canalicular MRP2
cohort. Use cytosolic ATP as for thyroid conjugate export and
distinguish ER access from transport across the cell surface. PMID 10421658,
recombinant human MRP2 vesicles, reports 183 and 104 pmol/min/mg
protein at 0.5 µM mono- and diglucuronide respectively. Borrow
their ratio for dilute substrate slopes, with no absolute time fit.

MAR01896. Resolve finite ER diester release for competition
between ABCC2 and sinusoidal ABCC3. PMID 22232210 supports
conjugate return to blood by mouse Abcc3. Adopt that direction
in human hepatocytes. OATP1B1 resolves sinusoidal return.
At equal UGT1A1 compare canalicular export as sinusoidal access
rises. Include the cytosolic intermediate and blood in diester
balance. No duplicate direct passage from ER to blood.

MAR01897. Assume reversible ER release of monoester at the
diester transit scale under equal accessible volumes. No specific
ER conduit inferred. Return can restore UGT1A1 substrate if export
slows. Count the free cytosolic monoester separately from the ER
and bile pools. Keep the ER ATP supply independent.

MAR06107. PMID 15083066, recombinant human MRP3 in MDCKII
vesicles transports both bilirubin conjugates. Assume equal
dilute coefficients for each with one ATP per trip. Include
sinusoidal monoester when counting the first glucuronate.

Compare second UGT1A1 transfer and ER UDP-glucuronate use as
radixin retention increases. Each monoester delivered to bile
escapes the second step. Count one pigment per ester and two
glucuronates per diester, including both canalicular products.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l08_bilirubin import di, mono
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rdx_abcc2 import active, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BiliaryPigment(Component):
    source = (
        "Borrow 1/(U² T) diester slope from T4-glucuronide at low "
        "combined occupancy. Assume one ATP per exported ester "
        "irrespective of glucuronide count. Buffer H+ and water."
    )
    retained: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _rate = activity * retained * fuel
    export_mono = cycle(rate=_rate * first * (183 / 104),
                        per_cycle=[move(1, first, single), move(1, fuel, spent), form(1, pi)],
                        publish_extent=True)
    export_di = cycle(rate=_rate * second,
                      per_cycle=[move(1, second, double), move(1, fuel, spent), form(1, pi)],
                      publish_extent=True)


class PigmentReturn(Component):
    source = (
        "Assume 1/T net ER release under export sink conditions. "
        "Borrow canalicular diester activity and ATP stoichiometry "
        "for sinusoidal export by full-length MRP3."
    )
    pump: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    plasma: Stock = reads_amount(U)
    blood: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release_mono = flow(source=intermediate, target=accessible,
                        rate=transit * intermediate, publish_total=True)
    return_mono = flow(source=accessible, target=intermediate,
                       rate=transit * accessible, publish_total=True)
    arrive = flow(source=lumen, target=cyt, rate=transit * lumen, publish_total=True)
    send_mono = cycle(rate=activity * pump * accessible * fuel,
                      per_cycle=[move(1, accessible, plasma), move(1, fuel, spent), form(1, pi)],
                      publish_extent=True)
    export = cycle(rate=activity * pump * cyt * fuel,
                   per_cycle=[move(1, cyt, blood), move(1, fuel, spent), form(1, pi)],
                   publish_extent=True)


mrp3 = cell.stock(cytosol, "sinusoidal_abcc3", U)
available = cell.stock(cytosol, "bilirubin_monoglucuronide", U)
cyt = cell.stock(cytosol, "bilirubin_diglucuronide", U)
plasma = cell.stock(cytosol, "sinusoidal_bilirubin_monoglucuronide", U)
blood = cell.stock(cytosol, "sinusoidal_bilirubin_diglucuronide", U)
single = cell.stock(cytosol, "bile_bilirubin_monoglucuronide", U)
double = cell.stock(cytosol, "bile_bilirubin_diglucuronide", U)
parts: tuple[Component, ...] = (
    BiliaryPigment(retained=active, first=available, second=cyt, single=single, double=double,
                   fuel=atp_c, spent=adp_c, pi=phosphate_c),
    PigmentReturn(pump=mrp3, intermediate=mono, accessible=available, lumen=di, cyt=cyt, blood=blood, plasma=plasma,
                  fuel=atp_c, spent=adp_c, pi=phosphate_c).named("mrp2_pigment_pigmentreturn"),
    synthesis(mrp3, 0 * U / T, source="Optional hepatic ABCC3 delivery."),
    degradation(mrp3, 0.1 / T, source="Borrow ABCC2 10 T mobile lifetime."),
    Access(pool=cyt).named("bilirubin_diester_access"),
    Access(pool=available).named("cytosolic_bilirubin_monoester_access"),
    Access(pool=mono).named("bilirubin_monoester_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (single, double, mrp3, cyt, blood, plasma, available)}
