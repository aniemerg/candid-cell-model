"""Cytosolic tubulin folding competes with ACTB for the same CCT slots.

Reactome R-HSA-389961 and R-HSA-389954 use eight exchanged nucleotides
and one hydrolysis round per released intermediate. Interpret free CCT
as ADP-loaded. ATP-bound states retain eight adenylates per slot. Apply
the alpha scheme also to beta as an approximation. Supply distinct
unfolded chains here, excluding them from l02_competition.waiting.
Compare balanced and beta-limited pulses at equal total chain input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_folding import cct
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FoldingRound(Component):
    source = (
        "Assume chains ready for handoff. Borrow other CCT clients' "
        "1/(U T) binding and split their 2 T residence equally across "
        "exchange and release at unit nucleotides. First-order ATP "
        "dependence approximates a rate-limiting exchange, without "
        "an eighth-order encounter. Buffered water and protons."
    )
    free: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * free * chain,
                 per_cycle=[spend(1, free), spend(1, chain), form(1, waiting)])
    load = cycle(rate=exchange * waiting * atp,
                 per_cycle=[spend(1, waiting), spend(8, atp), form(1, closed), form(8, adp)],
                 publish_extent=True)
    fold = cycle(rate=release * closed * gtp,
                 per_cycle=[spend(1, closed), spend(1, gtp), form(1, free),
                            form(1, intermediate), form(8, pi)])


class HeterodimerRelease(Component):
    source = (
        "PMID 10446175, tubulin cofactor-dependent beta GTP hydrolysis "
        "and release. Pool cofactor activities and rapid beta GDP exchange "
        "to supply assembly-ready GTP dimers. Assume low occupancy, one "
        "productive encounter per T at 1 U of each partner. Retain both "
        "GTPs in the delivered dimer and omit downstream nucleotide cycling."
    )
    sites: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    pair = cycle(rate=activity * sites * alpha * beta * gtp,
                 per_cycle=[spend(1, alpha), spend(1, beta), spend(1, gtp),
                            form(1, dimer), form(1, gdp), form(1, pi)], publish_extent=True)


def folding(chain):
    return FoldingRound(
        free=cct, atp=atp_c, adp=adp_c, gtp=gtp, pi=phosphate_c,
        chain=cell.stock(cytosol, chain + "_tubulin_unfolded", U),
        waiting=cell.stock(cytosol, chain + "_tubulin_cct_adp", U),
        closed=cell.stock(cytosol, chain + "_tubulin_cct_atp", U),
        intermediate=cell.stock(cytosol, chain + "_tubulin_gtp_intermediate", U),
    ).named("fold_" + chain + "_tubulin")


alpha = folding("alpha")
beta = folding("beta")
sites = cell.stock(cytosol, "active_tubulin_folding_cofactors", U)
assembly = HeterodimerRelease(sites=sites, alpha=alpha.intermediate, beta=beta.intermediate,
                              gtp=gtp, gdp=gdp, pi=phosphate_c, dimer=soluble)
parts: tuple[Component, ...] = (
    alpha, beta, assembly,
    synthesis(sites, 0.05 * U / T, source="Assume unit effective cofactor capacity."),
    degradation(sites, 0.05 / T, source="Assume 20 T lifetime relative to 2 T handoff."),
)
# Each chain enters one dimer. Waiting and closed each occupy one CCT.
start: dict[Stock, Quantity] = {
    stock: 0 * U for step in (alpha, beta)
    for stock in (step.chain, step.waiting, step.closed, step.intermediate)
}
start[sites] = 1 * U
