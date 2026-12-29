"""OPR-Q6IMN6-O75581. PMID 18762581, CAPRIN2 promotes GSK3
phosphorylation and subsequent Axin association. Model one productive
LRP6 per assembled scaffold as a lower-complexity encounter, leaving
higher receptor clustering unresolved. Compare Axin retention with
matched WNT3A and GSK3B. Track receptor and ligand in docked before
entry to the shared primed state. Count three CAPRIN2 chains per
free or docked trimer. No subunit turnover during the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l06_cdk14 import primed
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaprinAssembly(Component):
    source = (
        "PMID 25331957. Extrapolate C1q-domain trimerization to "
        "full-length scaffold, assuming one T initial chain depletion "
        "at 1 U chains. Borrow DVL3 recruitment, escape and priming "
        "timescales. Assume rapid scaffold recovery after transfer."
    )
    chain: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    assembly = parameter((1 / 3) / (U * U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=assembly * chain * chain * chain,
                     per_cycle=[spend(3, chain), form(1, trimer)])
    recruit = cycle(rate=encounter * receptor * trimer,
                    per_cycle=[move(1, receptor, docked), spend(1, trimer)])
    escape = cycle(rate=release * docked, per_cycle=[move(1, docked, receptor), form(1, trimer)])
    prime = cycle(rate=activity * docked * kinase * atp,
                  per_cycle=[move(1, docked, primed), form(1, trimer), move(1, atp, adp)],
                  publish_extent=True)


chain, trimer, docked = (
    cell.stock(cytosol, name, U) for name in ("caprin2", "caprin2_trimer", "caprin2_wnt3a_fzd_lrp6")
)
parts: tuple[Component, ...] = (
    CaprinAssembly(chain=chain, trimer=trimer, receptor=engaged, docked=docked,
                   kinase=client, primed=primed, atp=atp_c, adp=adp_c),
    # Trimer assembly here and the OXT message contact in l12b_caprin2_oxt
    # both claim this chain, which carried no allocation policy. Add the one
    # policy here, in the owner's file, at the usual two uses per T.
    Access(pool=chain).named("caprin2_chain_access"),
)
start: dict[Stock, Quantity] = {chain: 0 * U, trimer: 0 * U, docked: 0 * U}
