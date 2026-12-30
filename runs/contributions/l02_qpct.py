"""A secretory TRH precursor pulse draws on shared COPII machinery.

Q16769 GO:0016603 and row 451748. Mouse isoenzyme comparison
PMID 26351917 supports a secretory QC contribution to TRH maturation.
Track one sentinel site per precursor, not the total yield per chain.
ER, Golgi and granule labels follow l11_copii boundary bookkeeping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PeptideCyclization(Component):
    source = (
        "Assume processing after Golgi arrival exposes one N-terminal "
        "glutamine. Other processing including amidation implicit. Count "
        "one ammonium per cyclized site. Allow slow spontaneous closure "
        "(assumed 0.05/T versus 1/T at 1 U QPCT). Model eligibility "
        "for a mature peptide pool, not feedback on secretion."
    )
    arrived: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    spontaneous = parameter(0.05 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    expose = flow(source=arrived, target=substrate, rate=transit * arrived)
    cyclize = cycle(rate=(spontaneous + activity * enzyme) * substrate,
                    per_cycle=[spend(1, substrate), form(1, product), form(1, ammonium)],
                    publish_extent=True)


precursor, loaded, outbound, arrived, substrate, product, ammonium = (
    cell.stock(cytosol, "trh_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "exposed_gln", "pyroglutamate", "granule_nh4")
)
enzyme = cell.stock(cytosol, "granule_active_qpct", U)
export = coat.Budding(cargo=precursor, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=arrived).named("protrh_export")
processing = PeptideCyclization(arrived=arrived, substrate=substrate, enzyme=enzyme,
                                product=product, ammonium=ammonium)
supply = synthesis(enzyme, 0.1 * U / T, source="Balanced effective granule delivery at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Assumed 10 T active lifetime.")
parts: tuple[Component, ...] = (export, processing, supply, loss)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, precursor: 0 * U, loaded: 0 * U, outbound: 0 * U,
    arrived: 0 * U, substrate: 0 * U, product: 0 * U, ammonium: 0 * U,
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=substrate).named("bl_l02_qpct_substrate_access"),
)
