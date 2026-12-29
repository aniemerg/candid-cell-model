"""SEMA3A gates CRMP2 phosphorylation through intracellular kinases.

OPM-Q14563-Q16555. PMID 15676027 reports reduced tubulin affinity
after Ser522 phosphorylation and increased dual marks in dorsal root
ganglion neurons. Resolve Ser522 and Thr509 only. PMC2846290 supports
the NRP1/PLXNA1 context. Use matched surface and outside pools indexed
to cytosol following l06_sema3b. Treat each receptor and ligand as a
functional set. The ligand does not donate phosphate.

Compare tubulin loading and SEMA3B receptor assembly as SEMA3A varies
at fixed PLXNA1. Count the two marked pools toward CRMP2 with one and
two phosphate equivalents respectively. Count each new site once in
both receptor balances. No prediction of endocytosis or growth.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cdk5_tau import active
from runs.contributions.l01_crmp2 import free
from runs.contributions.l06_sema3b import plexin
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SemaphorinPriming(Component):
    source = (
        "Borrow SEMA3B committed capture and tau kinase rates, assuming "
        "low substrate occupancy. Approximate net receptor signaling as "
        "access of p35-CDK5 to free CRMP2 with 1 U half-scale. Share "
        "PLXNA1 at 2/T. Use negligible dimer affinity of marked forms "
        "as a limiting case. No mark removal over this short pulse."
    )
    ligand: Stock = reads_amount(U)
    nrp: Stock = reads_amount(U)
    plxn: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    cdk: Stock = reads_amount(U)
    gsk: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(plxn, capacity=limit * plxn, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * ligand * nrp * plxn,
                 per_cycle=[move(1, plxn, signal), spend(1, ligand), spend(1, nrp)])
    prime = cycle(rate=activity * cdk * carrier * atp * signal / (1 * U + signal),
                  per_cycle=[move(1, carrier, primed), move(1, atp, adp)], publish_extent=True)
    finish = cycle(rate=activity * gsk * primed * atp,
                   per_cycle=[move(1, primed, double), move(1, atp, adp)], publish_extent=True)


ligand, nrp1, site, primed, double = (
    cell.stock(cytosol, name, U) for name in (
        "sema3a_outside", "surface_nrp1", "liganded_nrp1_plxna1", "crmp2_ps522", "crmp2_ps522_pt509",
    )
)
# The liganded NRP1:PLXNA1 site is claimed by l01_plexin_rap pairing,
# by the priming term here and now by the mixed PLXNA1:PLXNA4 unit of
# l02b_plxna1_plxna4 (PMID 25335892), so it gets the one finite
# proportional ceiling of its owner.
parts: tuple[Component, ...] = (
    Access(pool=site).named("l01_liganded_nrp1_plxna1_access"),
    SemaphorinPriming(ligand=ligand, nrp=nrp1, plxn=plexin, signal=site,
                      cdk=active, gsk=client, carrier=free, primed=primed,
                      double=double, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, nrp1, site, primed, double)}
