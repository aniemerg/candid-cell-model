"""O75116 RHEA:17989. Smooth-type regulatory light chain scenario.

PMID 9139666 supports Rho kinase-dependent light chain monophosphorylation
in rabbit smooth muscle. PMID 24712327 supports inhibitory MYPT1 Thr696
in reconstituted human PP1 complexes. Transfer both activities to ROCK2
without assigning exclusive isoform specificity. Compare light chain
occupancy with and without the inhibitory branch at equal RhoA:GTP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l02_mypt1 import active, plain, modified, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_limk2 import inactive as limk2, active as active2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContractilePhosphorylation(Component):
    source = (
        "Rapid localization to membrane RhoA:GTP with negligible "
        "sequestration. Assume competing substrates of equal affinity, "
        "1 U half-scales and one transfer per T at unit inputs. Take "
        "complete inhibition as a limiting case. Assume retained PP1 "
        "during a 4 T recovery delay with implicit phosphatase."
    )
    gfap: Stock = reads_amount(U)
    gfap_p: Stock = reads_amount(U)
    limk: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    limk2: Stock = reads_amount(U)
    active2: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bare, capacity=ceiling * bare, grant=proportional)
    partition = share(phosphatase, capacity=ceiling * phosphatase, grant=proportional)
    turnover = parameter(6 / (U * T), nonnegative=True)
    inhibition = parameter(1, within=(0, 1))
    recovery = parameter(0.25 / T, nonnegative=True)
    _rate = turnover * kinase * atp * rho / ((1 * U + rho) * (1 * U + bare + limk + limk2 + gfap + inhibition * phosphatase))
    # Reactome R-HSA-3928577. Assume the same apparent affinity as MYPT1.
    # PMID 9099667. Lump three GFAP marks into one limiting encounter.
    mark_gfap = cycle(rate=_rate * gfap,
                      per_cycle=[move(1, gfap, gfap_p), move(3, atp, adp)], publish_extent=True)
    activate = cycle(rate=_rate * limk,
                     per_cycle=[move(1, limk, activated), move(1, atp, adp)], publish_extent=True)
    # PMID 11171090, 11018042. Transfer ROCK activity to ROCK2,
    # sharing apparent affinity with LIMK1. One phosphate stays on
    # Thr505 per activation. Compare DSTN and MYPT1 marking with
    # increasing resting LIMK2 at fixed RhoA:GTP and ROCK2.
    activate_second = cycle(rate=_rate * limk2, publish_extent=True,
                            per_cycle=[move(1, limk2, active2), move(1, atp, adp)])
    write = cycle(rate=_rate * bare,
                  per_cycle=[move(1, bare, marked), move(1, atp, adp)], publish_extent=True)
    block = cycle(rate=_rate * inhibition * phosphatase,
                  per_cycle=[move(1, phosphatase, inhibited), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * inhibited,
                    per_cycle=[move(1, inhibited, phosphatase), form(1, pi)])


gfap = cell.stock(cytosol, "assembly_ready_gfap", U)
gfap_p = cell.stock(cytosol, "rock_triphospho_gfap", U)
limk = cell.stock(cytosol, "inactive_limk1", U)
activated = cell.stock(cytosol, "active_limk1_pthr508", U)
kinase = cell.stock(cytosol, "competent_rock2", U)
inhibited = cell.stock(cytosol, "mypt1_pthr696_pp1", U)
route = ContractilePhosphorylation(gfap=gfap, gfap_p=gfap_p, limk=limk, activated=activated,
                                  limk2=limk2, active2=active2, kinase=kinase, rho=signal, bare=plain, marked=modified,
                                  phosphatase=active, inhibited=inhibited,
                                  atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Optional ROCK2 cohort without sustained supply."),
    degradation(kinase, 0.05 / T, source="Borrow cortical MRCK beta turnover scale."),
    # Inactive LIMK1 is spent by Thr508 activation here and by the RNF6
    # ubiquitination of l12_rnf6_limk1 (PMID 16204183), so its owner
    # carries the one allocation policy for it.
    Access(pool=limk).named("inactive_limk1_access"),
    # l01_gem_rock2 binds the competent kinase, which also retires.
    Access(pool=kinase).named("competent_rock2_access"),
)
# Count inhibited as one PP1 and one MYPT1. Light chain total remains fixed.
start: dict[Stock, Quantity] = {gfap: 0 * U, gfap_p: 0 * U, kinase: 0 * U, inhibited: 0 * U, limk: 0 * U, activated: 0 * U}
