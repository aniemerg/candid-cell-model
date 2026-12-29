"""Q96S79 RHEA:19669. PMID 17984325 supports RRP17 interaction
with CAPS1 and regulated ANP secretion in cardiomyocytes and mice.
Assume the human GTP state facilitates CAPS1-dependent release
under permissive calcium, without specifying nucleotide dependence
of binding. Divert a pulse of Golgi cargo to dense-core granules.
Preserve basal export for remaining cargo. Use independent synthetic
GTP hydrolysis (0.05/T by analogy to NRAS), with water buffered.
Retain GDP on the closed protein cohort. Count one proANP per cargo
unit reaching surface corin. Compare NPR1 occupancy at equal NPPA
supply and varying RRP17 loading."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow, move, share, proportional
from runs.contributions.l12_hand2 import golgi, outside
from runs.contributions.l10_nak import phosphate_c


class AtrialSecretion(Component):
    source = __doc__
    granule: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    packaging = parameter(0.5 / T, nonnegative=True)
    delivery = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.05 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(golgi, capacity=ceiling * golgi, grant=proportional)
    # Assume one T for release at unit partners, twice that for sorting.
    sort = flow(source=golgi, target=granule, rate=packaging * golgi * caps / (1 * U + caps))
    release = flow(source=granule, target=outside, rate=delivery * caps * loaded * granule,
                   publish_total=True)
    reset = cycle(rate=hydrolysis * loaded,
                  per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


granule = cell.stock(cytosol, "dense_core_proanp", U)
caps = cell.stock(cytosol, "atrial_caps1", U)
loaded = cell.stock(cytosol, "rasl10b_gtp", U)
resting = cell.stock(cytosol, "rasl10b_gdp", U)
reaction = AtrialSecretion(
    granule=granule,
    caps=caps,
    loaded=loaded,
    resting=resting,
    golgi=golgi,
    outside=outside,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    granule: 0 * U,
    caps: 0 * U,
    loaded: 0 * U,
    resting: 0 * U,
}
