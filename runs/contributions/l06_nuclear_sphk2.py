"""Human-GEM 2.2.0 MAR12082 (CC BY 4.0), Q9NRA0 RHEA:35848.
Compare K18 and K27 deacetylation over nuclear SPHK2 partition at
fixed cytosolic sphingosine. Hold one lipid, HDAC1 complex and
docking site in each inhibited unit. Preserve both kinase forms
and count one ATP per nuclear S1P. No external receptor signal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_sphk2 import active, atp_c, adp_c, sk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_corest import bound
from runs.nuclear_inventory import cell, nucleus


class NuclearPartition(Component):
    source = (
        "PMID 19729656 supports nuclear S1P synthesis by SPHK2. "
        "Model a mobile fraction with assumed 2 T exchange between "
        "cytosol and nucleus for both kinase and accessible free base. "
        "Assume rapid nuclear ATP and ADP exchange. Borrow SPHK2 "
        "1 U base midpoint and 1/T turnover at unit ATP. Only the "
        "unsaturated substrate is assigned nuclear access."
    )
    mobile: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    entry = parameter(0.5 / T, nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = flow(source=mobile, target=enzyme, rate=entry * mobile)
    release = flow(source=enzyme, target=mobile, rate=leave * enzyme)
    supply = flow(source=lipid, target=base, rate=exchange * lipid)
    restore = flow(source=base, target=lipid, rate=exchange * base)
    transfer = cycle(rate=activity * enzyme * donor * base / (1 * U + base),
                     per_cycle=[move(1, base, product), move(1, donor, spent)], publish_extent=True)


class InhibitedChromatin(SkaPairing):
    source = (
        "PMID 19729656 identifies direct S1P inhibition of HDAC1. "
        "Assume a single accessible site on chromatin-bound RCOR3 "
        "complexes, 1/(U T) capture and 2 T residence. During binding "
        "the occupied site is unavailable for catalysis or undocking."
    )


kinase, sph, s1p, held = states = tuple(cell.stock(nucleus, name, U) for name in (
    "active_sphk2", "sphingosine", "sphingosine_1_phosphate", "rcor3_hdac1_s1p",
))
parts: tuple[Component, ...] = (
    NuclearPartition(mobile=active, enzyme=kinase, lipid=sk.lipid, base=sph,
                     product=s1p, donor=atp_c, spent=adp_c),
    InhibitedChromatin(first=bound, second=s1p, pair=held),
    Access(pool=active).named("mobile_sphk2_access"),
    Access(pool=bound).named("docked_rcor3_hdac1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
