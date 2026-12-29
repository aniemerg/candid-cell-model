"""ER boundary bookkeeping as in l02_uggt2.

Q9NTN3 713473 (TAS), 713480-1 (IEA), NCBI Gene 23169. Supply B3GALNT2 via
UDP-GalNAc alongside UDP-glucuronate. Human GALE (UniProt Q14376)
also epimerizes UDP-HexNAc. Borrow l03_gale symmetric dilute rates
with enzyme-bound NAD retained. R-HSA-8931648 uses the existing ER
B3GALNT2 reaction in l10_pomgnt2. Existing
l08_thyroxine assumes immediate access for a separate UGT1A3 route.
Withhold its substrate when isolating this transport pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_has1 import uronate
from runs.contributions.l02_uggt2 import ump_er
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import donor
from runs.contributions.l03_gale import enzyme
from runs.contributions.l10_pomgnt2 import galnac, glcnac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UroneTransport(Component):
    source = (
        "Assume 1:1 UMP countertransport and a net inward pulse. Match "
        "l02_uggt2 uptake at unit carrier and donor, 1/T per luminal "
        "UMP, sharing up to two such requests before proportional scaling."
    )
    active: Stock = reads_amount(U)
    epimerase: Stock = reads_amount(U)
    glcnac: Stock = reads_amount(U)
    glcnac_er: Stock = reads_amount(U)
    galnac_c: Stock = reads_amount(U)
    galnac_er: Stock = reads_amount(U)
    source_sugar: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    limit = parameter(2 * U / T, nonnegative=True)
    access = share(counter, capacity=limit, grant=proportional)
    # Hum Mol Genet 28:3543 (2019) in vitro SLC35D1 Km 6 µM UDP-GlcA
    # versus 27–37 µM UDP-HexNAc group. Use only ~5-fold
    # ratio. Assume equal turnover, 1 U GlcA half scale, one common site.
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    epimerize = parameter(1 / (U * T), nonnegative=True)
    availability = parameter(2 / T, nonnegative=True)
    sugars = share(galnac_c, capacity=availability * galnac_c, grant=proportional)
    forward = flow(source=glcnac, target=galnac_c, rate=epimerize * epimerase * glcnac)
    reverse = flow(source=galnac_c, target=glcnac, rate=epimerize * epimerase * galnac_c)
    # R-HSA-8879117. Deliver UDP-GlcNAc to the same lumen as
    # POMGNT2. Equal apparent affinity within the measured group.
    _weighted = galnac_c * 0.2
    _glucose = glcnac * 0.2
    _rate = activity * active * counter / (half + source_sugar + _weighted + _glucose)
    prime = cycle(rate=_rate * _glucose,
                  per_cycle=[move(1, glcnac, glcnac_er), move(1, counter, returned)],
                  publish_extent=True)
    replenish = cycle(rate=_rate * _weighted,
                      per_cycle=[move(1, galnac_c, galnac_er), move(1, counter, returned)],
                      publish_extent=True)
    supply = cycle(rate=_rate * source_sugar,
                   per_cycle=[move(1, source_sugar, lumen), move(1, counter, returned)],
                   publish_extent=True)


galnac_c = cell.stock(cytosol, "udp_galnac", U)
active = cell.stock(cytosol, "er_slc35d1", U)
lumen = cell.stock(cytosol, "er_luminal_udp_glucuronate", U)
route = UroneTransport(active=active, epimerase=enzyme, glcnac=donor, glcnac_er=glcnac,
                       galnac_c=galnac_c, galnac_er=galnac,
                       source_sugar=uronate, lumen=lumen, counter=ump_er, returned=ump)
supply = synthesis(active, 0 * U / T, source="Optional active transporter pulse only.")
loss = degradation(active, 0.2 / T, source="Borrow 5 T lifetime from ER quality control cohort.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {galnac_c: 0 * U, active: 0 * U, lumen: 0 * U}
