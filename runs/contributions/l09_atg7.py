"""One pool of ATG7 active sites feeds both conjugation pathways.

R03 O95352 row 86895 GO:0006497 IDA. Noda et al., Mol Cell 2011
(PII S1097276511007684), structural and biochemical work on yeast
Atg7: borrow activation before E2 transfer, not species-specific rates.
Count active sites in assembled dimers. Assume independent sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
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


class E2Transfer(Component):
    source = (
        "Reactome R-HSA-5681981 and R-HSA-5681999, PMID 16963840. "
        "One LC3 or ATG12 thioester passes from E1 to cognate E2 "
        "without another ATP. Assume equal docking and exchange rates "
        "for the two E2s, with 0.5 T residence after exchange."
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
    # R-HSA-5682893. Allow failed encounters to return loaded E1.
    # At 1 U E2 the assumed mean time to successful exchange is
    # 1 T = (1/3 + 1/3) T / (2/3 success per encounter).
    association = parameter(3 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    exchange = parameter(2 / T, nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    dock = cycle(rate=association * donor * e2,
                 per_cycle=[spend(1, donor), spend(1, e2), form(1, docked)])
    dissociate = cycle(rate=escape * docked,
                       per_cycle=[spend(1, docked), form(1, donor), form(1, e2)])
    handoff = cycle(rate=exchange * docked,
                    per_cycle=[spend(1, docked), form(1, associated)])
    separate = cycle(rate=off * associated,
                     per_cycle=[spend(1, associated), form(1, e1), form(1, charged)])


class ATG5Conjugation(Component):
    source = (
        "R-HSA-5682690. PMID 23202584 human conjugate structure "
        "supports recruitment by ATG16L1. Count monomer equivalents "
        "in the assembled ligase and assume rapid oligomerization. "
        "Divide the old 1 T delay equally between conjugation, E2 "
        "departure and recruitment at unit free partner amounts."
    )
    e2: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    encounter: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    # R-HSA-5682010. Borrow direct Atg5 recognition from structural
    # work (PMID 22682742). Scale E2 docking rates threefold to retain
    # 1/3 T mean delay to transfer at 1 U free ATG5, retries included.
    binding = parameter(9 / (U * T), nonnegative=True)
    escape = parameter(3 / T, nonnegative=True)
    transfer = parameter(6 / T, nonnegative=True)
    discharge = parameter(3 / T, nonnegative=True)
    capture = parameter(3 / (U * T), nonnegative=True)
    recognize = cycle(rate=binding * charged * acceptor,
                      per_cycle=[spend(1, charged), spend(1, acceptor), form(1, encounter)])
    release = cycle(rate=escape * encounter,
                    per_cycle=[spend(1, encounter), form(1, charged), form(1, acceptor)])
    conjugate = cycle(rate=transfer * encounter,
                      per_cycle=[spend(1, encounter), form(1, occupied)])
    detach = cycle(rate=discharge * occupied,
                   per_cycle=[spend(1, occupied), form(1, e2), form(1, released)])
    recruit = cycle(rate=capture * released * recruiter,
                    per_cycle=[spend(1, released), spend(1, recruiter), form(1, ligase)])


atg5 = cell.stock(cytosol, "free_atg5", U)
atg16 = cell.stock(cytosol, "available_atg16l1", U)
encounter5 = cell.stock(cytosol, "atg10_atg12_encounter_atg5", U)
occupied5 = cell.stock(cytosol, "atg10_product_atg12_atg5", U)
conjugate = cell.stock(cytosol, "released_atg12_atg5", U)
docked3 = cell.stock(cytosol, "atg7_lc3_docked_atg3", U)
associated3 = cell.stock(cytosol, "atg7_dimer_site_atg3_lc3", U)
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
    E2Transfer(e1=site, donor=bound8, e2=ph.atg3, docked=docked3,
               associated=associated3, charged=ph.charged).named("load_atg3"),
    Access(pool=docked3).named("atg3_dock_access"),
    E2Transfer(e1=site, donor=bound12, e2=atg10, docked=docked,
               associated=associated, charged=loaded10).named("load_atg10"),
    Access(pool=encounter5).named("atg5_encounter_access"),
    ATG5Conjugation(encounter=encounter5, e2=atg10, charged=loaded10, acceptor=atg5, occupied=occupied5,
                    released=conjugate, recruiter=atg16, ligase=ph.active),
    # Loss of the tripartite product already occurs in l09_phagophore.
    *(synthesis(s, 0.1 * U / T, source="Match ATG12 supply assuming stoichiometric assembly.")
      for s in (atg5, atg16)),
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
    encounter5: 0 * U, atg5: 1 * U, atg16: 1 * U, occupied5: 0 * U, conjugate: 0 * U,
    docked3: 0 * U, associated3: 0 * U,
    docked: 0 * U, intermediate8: 0 * U, intermediate12: 0 * U,
    pair8: 0 * U, pair12: 0 * U, associated: 0 * U, atg10: 1 * U, loaded10: 0 * U,
    site: 0.5 * U, lc3: 1 * U, bound8: 0 * U, bound12: 0 * U,
}


# ATG7 (UniProt O95352) supplies the cytosol pool read by Activation.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "ATG7", site, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
