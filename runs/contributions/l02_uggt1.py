"""Q9NYU2, eLife 63997 (human cell glycoproteomics and maturation
assays) identifies pro-IGF1R as a UGGT1 client. Select a recoverable
cohort requiring one extra glucose per precursor, with a single
productive calnexin pass. Two released chains assemble before export.
Follow one receptor dimer through two effective Golgi cleavages to
l06_igf1r and IRS1 marking. No assertion that all IGF1R requires
reglucosylation. Vary M8B demand at fixed precursor and donor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l10_uggt1 as qc, l11_copii as coat
from runs.contributions.l02_calr import CalreticulinPass
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l06_igf1r import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorPass(CalreticulinPass):
    source = "Borrow M8B calnexin capture 1/(U T) and 1 T residence for pro-IGF1R."


class ProIgfMaturation(Component):
    source = (
        "Borrow unit encounter scale, 2 T UGGT1 residence at 1 U "
        "UDP-glucose and 1 T glucosidase step at 1 U enzyme. Assume "
        "pair symmetry and one furin encounter per precursor, with "
        "other convertases omitted. Peptide fragments implicit."
    )
    chain: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    convertase: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * chain * transferase,
                 per_cycle=[move(1, chain, busy), spend(1, transferase)])
    reglucosylate = cycle(rate=transfer * busy * donor,
                          per_cycle=[move(1, busy, marked), move(1, donor, spent), form(1, transferase)])
    trim = cycle(rate=encounter * after * hydrolase,
                 per_cycle=[move(1, after, folded), form(1, sugar)])
    dimerize = cycle(rate=encounter * folded * folded / 2,
                     per_cycle=[spend(2, folded), form(1, paired)])
    first = flow(source=arrived, target=single, rate=2 * encounter * convertase * arrived)
    second = flow(source=single, target=ready, rate=encounter * convertase * single)


chain, busy, marked, held, after, folded, paired, loaded, outbound, arrived, single, ready = states = tuple(
    cell.stock(cytosol, "pro_igf1r_" + name, U) for name in (
        "er", "uggt1", "glc1", "canx", "released", "folded", "dimer", "copii",
        "outbound", "golgi", "one_cut", "both_cut",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=qc.uggt1).named("uggt1_receptor_access"),
    ProIgfMaturation(chain=chain, transferase=qc.uggt1, busy=busy, donor=qc.donor, spent=qc.udp,
                     marked=marked, after=after, hydrolase=qc.enzyme, sugar=qc.glucose,
                     folded=folded, paired=paired, arrived=arrived, convertase=furin,
                     single=single, ready=ready),
    ReceptorPass(free=qc.canx, client=marked, held=held, released=after),
    coat.Budding(cargo=paired, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=arrived).named("igf1r_export"),
    coat.SurfaceDelivery(arrived=ready, exposed=free).named("igf1r_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
