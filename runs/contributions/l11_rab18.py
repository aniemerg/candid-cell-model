"""Link ER TAG production to droplet lipolysis in a matched lipid pulse.

Use the PNPLA2 scenario with sn-2 palmitate in the ER DAG precursor.
Enable the route only by supplying Rab18 in this cohort. Count intact
ER and droplet TAG plus lipolysis events against TMEM68 production.
Follow palmitoyl-CoA availability for CPT1 after droplet delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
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
        "GEF. Xu et al. J Cell Biol 217:975 (2018) ER-droplet contacts "
        "in murine preadipocytes. Assume sufficient NRZ/SNARE and net "
        "TAG transfer into growing droplets, at the CERT 0.2/T scale "
        "per unit active contact. Borrow DENND3 exchange and effective "
        "hydrolysis rates with buffered water, fixed Rab total and "
        "dilute substrates for shared Rab3GAP."
    )
    gef: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    source_tag: Stock = reads_amount(U)
    target_tag: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    transit = parameter(0.2 / (U * T), nonnegative=True)
    load = cycle(rate=exchange * gef * off * donor,
                 per_cycle=[move(1, off, on), move(1, donor, displaced)])
    reset = cycle(rate=hydrolysis * on, per_cycle=[move(1, on, off), form(1, pi)])
    delivery = flow(source=source_tag, target=target_tag,
                    rate=transit * on * source_tag, publish_total=True)


inactive = cell.stock(cytosol, "rab18_gdp", U)
active = cell.stock(cytosol, "droplet_rab18_gtp", U)
parts: tuple[Component, ...] = (
    DropletContact(gef=rab3gap, off=inactive, on=active, donor=gtp, displaced=gdp,
                   pi=phosphate_c, source_tag=er, target_tag=droplet),
)
start: dict[Stock, Quantity] = {inactive: 0 * U, active: 0 * U}
