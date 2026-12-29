"""Link ER TAG production to droplet lipolysis in a matched lipid pulse.

Use the PNPLA2 scenario with sn-2 palmitate in the ER DAG precursor.
Enable the route only by supplying Rab18 in this cohort. Count intact
ER and droplet TAG plus lipolysis events against TMEM68 production.
Follow palmitoyl-CoA availability for CPT1 after droplet delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_pnpla2 import tag as droplet
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab3gap1 import gap as rab3gap
from runs.contributions.l12_tmem68 import tag as er
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DropletContact(Component):
    source = (
        "Q9NP72 RHEA:19669, PMID 24891604 Rab3GAP heterodimer as Rab18 "
        "GEF. R-HSA-8850041 GDP release by assembled RAB3GAP1:2. Xu et al. J Cell Biol 217:975 (2018) ER-droplet contacts "
        "in murine preadipocytes. Assume sufficient NRZ/SNARE and net "
        "TAG transfer into growing droplets, at the CERT 0.2/T scale "
        "per unit active contact. Borrow DENND3 exchange and effective "
        "hydrolysis rates with buffered water, fixed Rab total and "
        "equal 2/T GDP release and GTP loading at unit inputs. Assume "
        "nucleotide-free complex protects the heterodimer and excludes "
        "Rab3 until GTP arrives. Allow GDP rebinding at half rate, "
        "3/T shared access. Total liver copies do not set free dimer."
    )
    gef: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    source_tag: Stock = reads_amount(U)
    target_tag: Stock = reads_amount(U)
    exchange = parameter(2 / (U * T), nonnegative=True)
    rebind = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    retention = share(recruited, capacity=limit * recruited, grant=proportional)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    displacement = parameter(2 / T, nonnegative=True)
    use = share(gef, capacity=limit * gef, grant=proportional)
    choice = share(complexed, capacity=limit * complexed, grant=proportional)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    transit = parameter(0.2 / (U * T), nonnegative=True)
    # R-HSA-8850040 specifies cytosolic GDP-Rab18 despite the title typo.
    # Count one heterodimer plus GDP-Rab18 in recruited. Assume buffered
    # chaperone release, GDI2-like unit encounter and 2 T escape.
    recruit = cycle(rate=recruitment * gef * off,
                    per_cycle=[move(1, off, recruited), spend(1, gef)], publish_extent=True)
    detach = cycle(rate=escape * recruited, per_cycle=[move(1, recruited, off), form(1, gef)])
    strip = cycle(rate=displacement * recruited,
                  per_cycle=[move(1, recruited, complexed), form(1, displaced)])
    abort = cycle(rate=rebind * complexed * displaced,
                  per_cycle=[move(1, complexed, recruited), spend(1, displaced)])
    load = cycle(rate=exchange * complexed * donor,
                 per_cycle=[move(1, complexed, on), form(1, gef), spend(1, donor)], publish_extent=True)
    reset = cycle(rate=hydrolysis * on, per_cycle=[move(1, on, off), form(1, pi)])
    delivery = flow(source=source_tag, target=target_tag,
                    rate=transit * on * source_tag, publish_total=True)


recruited = cell.stock(cytosol, "er_rab18_gdp_rab3gap1_2", U)
complexed = cell.stock(cytosol, "empty_rab18_rab3gap1_2", U)
inactive = cell.stock(cytosol, "rab18_gdp", U)
active = cell.stock(cytosol, "droplet_rab18_gtp", U)
parts: tuple[Component, ...] = (
    DropletContact(gef=rab3gap, recruited=recruited, complexed=complexed, off=inactive, on=active, donor=gtp, displaced=gdp,
                   pi=phosphate_c, source_tag=er, target_tag=droplet),
)
start: dict[Stock, Quantity] = {recruited: 0 * U, complexed: 0 * U, inactive: 0 * U, active: 0 * U}
