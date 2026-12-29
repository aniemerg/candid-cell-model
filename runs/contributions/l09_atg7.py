"""One pool of ATG7 active sites feeds both conjugation pathways.

R03 O95352 row 86895 GO:0006497 IDA. Noda et al., Mol Cell 2011
(PII S1097276511007684), structural and biochemical work on yeast
Atg7: borrow activation before E2 transfer, not species-specific rates.
Count active sites in assembled dimers. Assume independent sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Activation(Component):
    source = (
        "Assume one ATP to AMP and PPi per activation, with no abort. "
        "Resolve ATG3 for LC3 and ATG10 for ATG12. "
        "R-HSA-5681980. Assume reversible recognition before chemical "
        "activation, extending this order to LC3. Set equal rates for "
        "both modifiers to avoid imputing selectivity. At unit inputs "
        "capture and activation each take 0.5 T on average without "
        "dissociation. Assume 1 T residence when ATP is absent."
    )
    site: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    # R-HSA-9020616, PMC4038036 structural synthesis of Atg7 chemistry.
    # Mg assumed sufficient. Split the assumed 0.5 T chemistry equally
    # at unit ATP. Only the second intermediate can transfer to E2.
    adenylate: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    bind = parameter(2 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    efficiency = parameter(4 / (U * T), nonnegative=True)
    attack = parameter(4 / T, nonnegative=True)
    capture = cycle(rate=bind * site * modifier,
                    per_cycle=[spend(1, site), spend(1, modifier), form(1, encounter)])
    release = cycle(rate=off * encounter,
                    per_cycle=[spend(1, encounter), form(1, site), form(1, modifier)])
    load = cycle(
        rate=efficiency * encounter * atp,
        per_cycle=[spend(1, encounter), spend(1, atp),
                   form(1, adenylate), form(1, diphosphate)],
        publish_extent=True,
    )
    thioester = cycle(
        rate=attack * adenylate,
        per_cycle=[spend(1, adenylate), form(1, occupied), form(1, nucleotide)],
        publish_extent=True,
    )


class LC3Transfer(Component):
    source = "PMID 16963840. Assume unit free ATG3 matches prior 1/T transfer."
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    handoff = cycle(
        rate=transfer * occupied * acceptor,
        per_cycle=[spend(1, occupied), spend(1, acceptor), form(1, site), form(1, product)],
        publish_extent=True,
    )


class ATG10Transfer(Component):
    source = (
        "Reactome R-HSA-5681999 and PMID 16963840, mammalian conjugation. "
        "One ATG12 thioester passes from E1 to E2 without another ATP. "
        "Assume handoff matches LC3 at unit E2. Lump transfer to ATG5 "
        "and ATG16L1 recruitment at 1/T assuming both in excess."
    )
    e1: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    # R-HSA-5683583. Borrow the yeast Atg7 dimer/E2 architecture
    # (PMID 23142983). One occupied trans pair still counts as one
    # catalytic site. The dimer remains assembled on E2 dissociation.
    docked: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    # R-HSA-5682893. Allow failed encounters to return loaded E1.
    # At 1 U E2 the assumed mean time to successful exchange is
    # 1 T = (1/3 + 1/3) T / (2/3 success per encounter).
    association = parameter(3 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    exchange = parameter(2 / T, nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    discharge = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=association * donor * e2,
                 per_cycle=[spend(1, donor), spend(1, e2), form(1, docked)])
    dissociate = cycle(rate=escape * docked,
                       per_cycle=[spend(1, docked), form(1, donor), form(1, e2)])
    handoff = cycle(rate=exchange * docked,
                    per_cycle=[spend(1, docked), form(1, associated)])
    separate = cycle(rate=off * associated,
                     per_cycle=[spend(1, associated), form(1, e1), form(1, charged)])
    conjugate = cycle(rate=discharge * charged,
                      per_cycle=[spend(1, charged), form(1, e2), form(1, ligase)])


atg10 = cell.stock(cytosol, "free_atg10", U)
docked = cell.stock(cytosol, "atg7_atg12_docked_atg10", U)
associated = cell.stock(cytosol, "atg7_dimer_site_atg10_atg12", U)
loaded10 = cell.stock(cytosol, "atg10_atg12", U)
site = cell.stock(cytosol, "free_atg7_sites", U)
lc3 = cell.stock(cytosol, "activation_ready_lc3", U)
pair8 = cell.stock(cytosol, "atg7_lc3_encounter", U)
pair12 = cell.stock(cytosol, "atg7_atg12_encounter", U)
intermediate8 = cell.stock(cytosol, "atg7_lc3_adenylate", U)
intermediate12 = cell.stock(cytosol, "atg7_atg12_adenylate", U)
bound8 = cell.stock(cytosol, "atg7_lc3", U)
bound12 = cell.stock(cytosol, "atg7_atg12", U)
activate8 = Activation(site=site, modifier=lc3, encounter=pair8, occupied=bound8,
                       adenylate=intermediate8, atp=atp_c, nucleotide=amp, diphosphate=ppi).named("activate_lc3")
activate12 = Activation(site=site, modifier=ph.precursor, encounter=pair12, occupied=bound12,
                        adenylate=intermediate12, atp=atp_c, nucleotide=amp, diphosphate=ppi).named("activate_atg12")
parts: tuple[Component, ...] = (
    LC3Transfer(site=site, occupied=bound8, acceptor=ph.atg3, product=ph.charged),
    ATG10Transfer(e1=site, donor=bound12, e2=atg10, docked=docked, associated=associated,
                  charged=loaded10, ligase=ph.active),
    Access(pool=docked).named("atg10_dock_access"),
    Access(pool=atg10).named("atg10_access"),
    synthesis(atg10, 0.1 * U / T, source="Assume twice the shared E1 site supply."),
    degradation(atg10, 0.1 / T, source="Borrow free E1 lifetime, charged E2 protected."),
    Access(pool=pair8).named("lc3_encounter_access"),
    Access(pool=pair12).named("atg12_encounter_access"),
    activate8, activate12, Access(pool=site).named("atg7_access"),
    synthesis(site, 0.05 * U / T, source="Assume replacement at 0.5 U free sites."),
    degradation(site, 0.1 / T, source="Assume 10 T free lifetime, occupied sites protected."),
)
# Synthetic pulse matching the initial ATG3 charge. Site plus all E1-bound
# intermediates changes only through effective supply and loss.
start: dict[Stock, Quantity] = {
    docked: 0 * U, intermediate8: 0 * U, intermediate12: 0 * U,
    pair8: 0 * U, pair12: 0 * U, associated: 0 * U, atg10: 1 * U, loaded10: 0 * U,
    site: 0.5 * U, lc3: 1 * U, bound8: 0 * U, bound12: 0 * U,
}
