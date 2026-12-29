"""Q9NZV1. Does CRIM1 withhold BMP4 from the BMP2 receptor pool?

PMID 12805376 supports Golgi association and surface retention of
precursor BMP4. Select one effective transmembrane CRIM1 contact per
precursor dimer and one exposed pool of shared BMP2/4-compatible
receptor units. PMC524762 motivates ordered S1 then S2 processing.
Select complete FURIN processing with no degradation and keep both
prodomain fragment sets. Track mature ligand separately from BMP2.
No assignment to a specific CRIM1 cytosolic PDZ partner.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l06_sostdc1 import free, smad1, smad1_p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_copii import SurfaceDelivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BMP4Presentation(Component):
    source = (
        "Assume 1 T capture and each processing stage at unit "
        "partner, combining both chains per cut. Buffer water. "
        "Transfer BMP2 effective binding, residence and two-ATP "
        "SMAD1 activation scales without assuming receptor identity "
        "outside this selected shared cohort."
    )
    tether: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    s1: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    retention = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    retain = cycle(rate=retention * tether * pro, per_cycle=[move(1, pro, held), spend(1, tether)])
    first = cycle(rate=cleavage * enzyme * pro, per_cycle=[move(1, pro, s1)])
    second = cycle(rate=cleavage * enzyme * s1, per_cycle=[move(1, s1, ready), form(2, fragments)])
    bind = cycle(rate=capture * ligand * receptor, per_cycle=[move(1, ligand, bound), spend(1, receptor)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, ligand), form(1, receptor)])
    signal = cycle(rate=activity * bound * substrate * atp,
                   per_cycle=[move(1, substrate, product), move(2, atp, adp)], publish_extent=True)


tether, pro, held, retained, s1, fragments, ready, ligand, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "golgi_crim1", "golgi_probmp4", "golgi_crim1_probmp4", "surface_crim1_probmp4",
        "golgi_bmp4_s1", "golgi_bmp4_prodomain_sets", "golgi_bmp4", "bmp4_outside", "bmp4_receptor_units",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=pro).named("probmp4_access"),
    BMP4Presentation(tether=tether, pro=pro, held=held, enzyme=furin, s1=s1, fragments=fragments,
                     ready=ready, ligand=ligand, receptor=free, bound=bound, substrate=smad1,
                     product=smad1_p, atp=atp_c, adp=adp_c),
    SurfaceDelivery(arrived=held, exposed=retained).named("crim1_probmp4_delivery"),
    SurfaceDelivery(arrived=ready, exposed=ligand).named("bmp4_secretion"),
)
# Compare shared BMP2 occupancy and SMAD1 phosphorylation across
# CRIM1 inputs. Retained includes one precursor dimer and one tether.
# Each successful S2 completion yields two prodomain sets.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
