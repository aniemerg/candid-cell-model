"""PMID 26192437, cultured mammalian mitotic cells. PLK1-primed,
CDK1-activated LRRK1 phosphorylates the gamma-tubulin binding motif
of CDK5RAP2 and promotes association. Share the BRSK1 substrate pool
without implying the BRSK1 Ser131 mark on these rings.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_nme7 import RingActivation
from runs.contributions.l05_brsk1 import gamma
from runs.contributions.l06_ift74 import soluble, polymer
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation
from cellmodel import proportional, share


class MitoticRecruitment(Component):
    source = (
        "Borrow BRSK1 unit-input transfer. Assume one effective mark "
        "persists for this mitotic pulse. Neglect resting association. "
        "Borrow NME7 binding and 14 gamma per ring (PMID 38609661) "
        "with one scaffold contact and basal growth per gamma."
    )
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=limit * pool, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    write = cycle(rate=transfer * enzyme * scaffold * atp,
                  per_cycle=[move(1, scaffold, marked), move(1, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "centrosomal_active_lrrk1", U)
scaffold = cell.stock(cytosol, "centrosomal_cdk5rap2", U)
marked = cell.stock(cytosol, "phospho_cdk5rap2", U)
bound = cell.stock(cytosol, "phospho_cdk5rap2_gamma_ring", U)
parts: tuple[Component, ...] = (
    MitoticRecruitment(enzyme=active, scaffold=scaffold, marked=marked, pool=gamma,
                       atp=atp_c, adp=adp_c),
    RingActivation(enzyme=marked, gamma=gamma, occupied=bound, dimers=soluble,
                   lattice=polymer, gain=1).named("cdk5rap2_recruitment"),
    synthesis(active, 0 * U / T, source="Optional supply of centrosome-activated LRRK1."),
    degradation(active, 0.1 / T, source="Assume BRSK1 active residence of 10 T."),
)
# Vary active kinase with fixed scaffold and BRSK1. Count 14 gamma per
# occupied ring in both NME7 and CDK5RAP2 and one scaffold in the latter.
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, scaffold, marked, bound)}
