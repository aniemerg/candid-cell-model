"""For a linear MAP1B pulse disable lumped initiation in l05_cap and
l05_eif4a. Vary eIF4B/H allotments. Each scanning complex holds one
licensed message, one ribosome equivalent and one initiator factor set.
Committed ribosomes finish on the existing l05_cap translation route.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs import delivery_sources
from runs.contributions import l05_cap as cap
from runs.contributions.l05_eif4a import active
from runs.contributions.l05_eif3e import assembled as eif3
from runs.contributions.l05_exchange import ready, spent
from runs.contributions.l05_cdh1_translation import eif5, factor
from runs.contributions.l05_processome import spare
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.translation import free
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LinearInitiation(Component):
    source = (
        "Reactome 99 R-HSA-157849: eIF4G-eIF3 contact recruits 43S to "
        "eIF4F/B/H-loaded linear message. Use MAP1B as illustrative capped "
        "template without asserting its conformation. Pool 43S assembly "
        "with recruitment, release matching 60S, buffer only "
        "initiator tRNA. CPX-6036, R-HSA-72555 and PMID 17322308: "
        "one complete eIF3 allotment per scanning or recognized message, "
        "including required partners without assigning EIF3G copy number. "
        "Return eIF3 on commitment like CDC25C. Match prior recruitment "
        "at 1 U assembled eIF3. Read helicase during scanning. "
        "Count matched B/H allotments over a closed pulse. Assume one "
        "start/T at unit inputs and 3/T cap access. Reactome 99 "
        "R-HSA-72621: assume eIF4A assistance without assigning a "
        "mechanical role. Charge one ATP per scan as a lower-bound "
        "scenario, 1 T at unit ATP and helicase. Retain factors in "
        "48S through recognition. Reactome 99 R-HSA-72697 and R-HSA-72619: "
        "pool recognition and eIF5-dependent GTP hydrolysis, with GDP "
        "retained on eIF2. Reuse l05_cdh1_translation factor pools and "
        "rates for recognition and joining. eIF5B hydrolysis releases 80S."
        " P41567 PMID 9732867 and NAR 50:5282 (2022): reserve one "
        "eIF1 from 43S recruitment until the recognition event. Match "
        "the original unit-input recruitment rate at 1 U free eIF1. "
        "P47813, PMID 9732867 and DOI 10.1038/s41586-022-04858-z: count "
        "one EIF1AX through scanning, recognition and 60S joining. Pool "
        "its exit into eIF5B release. Match earlier recruitment at 1 U "
        "free EIF1AX. T has no mapping to hepatocyte turnover hours."
    )
    template: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    eif1: Stock = reads_amount(U)
    eif1a: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    eif5: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    spent_factor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    access_rate = parameter(3 / T, nonnegative=True)
    cap_access = share(template, capacity=access_rate * template, grant=proportional)
    recruitment = parameter(1 / (U * U * U * U * U * U * T), nonnegative=True)
    commitment = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=recruitment * template * ribosome * accessory * initiator * eif1 * eif1a * scaffold,
                    per_cycle=[move(1, ribosome, occupied), spend(1, template),
                               spend(1, accessory), spend(1, initiator), spend(1, eif1), spend(1, eif1a),
                               spend(1, scaffold), form(1, large)])
    scanning_rate = parameter(1 / (U * U * T), nonnegative=True)
    scan = cycle(rate=scanning_rate * occupied * helicase * atp,
                 per_cycle=[move(1, occupied, recognized), move(1, atp, adp), form(1, pi)],
                 publish_extent=True)
    recognize = cycle(rate=commitment * recognized * eif5,
                      per_cycle=[move(1, recognized, small), form(1, discharged), form(1, pi),
                                 form(1, template), form(1, accessory), form(1, scaffold),
                                 form(1, eif1)], publish_extent=True)
    joining = parameter(2 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    join = cycle(rate=joining * small * large * factor * gtp,
                 per_cycle=[move(1, small, joined), spend(1, large), spend(1, factor), spend(1, gtp)])
    start_chain = cycle(rate=release * joined,
                        per_cycle=[move(1, joined, engaged), form(1, spent_factor), form(1, eif1a),
                                   form(1, pi)], publish_extent=True)


class Eif5bRecycling(Component):
    source = (
        "Reactome 99 R-HSA-72502 and R-HSA-72706, PMID 10659855. "
        "One GDP remains on eIF5B after release from 80S. This is distinct "
        "from the CDH1-bound post state. Assume 0.5 T for GDP release, "
        "then allow free eIF5B to compete for CDH1 and both other starts. "
        "At fixed GTP compare recruitment delays and free GDP recovery."
    )
    complex_: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    release = parameter(2 / T, nonnegative=True)
    reset = cycle(rate=release * complex_,
                  per_cycle=[move(1, complex_, available), form(1, nucleotide)], publish_extent=True)


class Eif1Access(Component):
    source = "Two template classes plus turnover share three requests per T."
    pool: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


spent_factor = cell.stock(cytosol, "released_eif5b_gdp", U)
eif1 = cell.stock(cytosol, "free_eif1", U)
eif1a = cell.stock(cytosol, "free_eif1ax", U)
accessory = cell.stock(cytosol, "eif4b_eif4h_allotments", U)
scanning = cell.stock(cytosol, "map1b_linear_scanning", U)
recognized = cell.stock(cytosol, "map1b_linear_48s", U)
small = cell.stock(cytosol, "linear_post_recognition_40s", U)
joined = cell.stock(cytosol, "linear_joined_eif5b_80s", U)
initiation = LinearInitiation(scaffold=eif3, eif1=eif1, eif1a=eif1a, template=cap.licensed, ribosome=free, accessory=accessory,
                              helicase=active, initiator=ready, discharged=spent,
                              occupied=scanning, engaged=cap.engaged, recognized=recognized,
                              small=small, large=spare, eif5=eif5, factor=factor,
                              gtp=gtp, spent_factor=spent_factor, joined=joined,
                              atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    initiation, Eif1Access(pool=eif1),
    Eif5bRecycling(complex_=spent_factor, available=factor, nucleotide=gdp),
    Eif1Access(pool=eif1a).named("eif1ax_access"),
    synthesis(eif1a, 0.05 * U / T, source="Borrow idle scale of 1 U from eIF1."),
    degradation(eif1a, 0.05 / T, source="Borrow illustrative 20 T lifetime for free factor."),
    degradation(eif1, 0.05 / T, source="Assume free eIF1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {spent_factor: 0 * U, eif1a: 1 * U, eif1: 1 * U, accessory: 0 * U, scanning: 0 * U, recognized: 0 * U, small: 0 * U, joined: 0 * U}


class Eif1Feedback(Component):
    source = (
        "PMID 20921384 human eIF1 reporter: higher eIF1 disfavors "
        "initiation in its own weak context. Assume rapid sampling "
        "without persistent factor sequestration. Half acceptance at "
        "the nominal 1 U free factor. Borrow Translation loading and "
        "completion, implicit energy and amino acids. A stable 0.1 U "
        "message pulse at 1 U ribosomes then requests 0.05 U/T starts, "
        "matching the previous supply before competition and transit."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    stringency = parameter(1 / U, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    initiate = flow(source=ribosome, target=engaged,
                    rate=loading * message * ribosome / (1 + stringency * factor), publish_total=True)
    finish = cycle(rate=turnover * engaged,
                   per_cycle=[move(1, engaged, ribosome), form(1, factor)], publish_extent=True)


eif1_message = cell.stock(cytosol, "eif1_mrna", U)
eif1_engaged = cell.stock(cytosol, "eif1_ribosomes", U)
parts += (Eif1Feedback(factor=eif1, message=eif1_message, ribosome=free, engaged=eif1_engaged),)
start.update({eif1_message: 0.1 * U, eif1_engaged: 0 * U})


# Human P47813, PDB 7QP6 and PMID 35732735. Supply a recruitable cytosolic EIF1AX chain
# distinct from eIF1. The 40S retains eIF1A through joining. The GTPase and its recycling
# remain separate.
# Select EIF1AX in expression_sources.DETAILED for one translated chain per completion and a
# mean 144/400 T wait from the reviewed human UniProtKB chain length. Baseline synthesis
# otherwise stays in place. Assume one 1/T folding step. Start with the target mRNA amount.
# Optional HEPATOCYTE weighting uses Human Protein Atlas hepatocyte RNA, ENSG00000173674 at
# 216.8 nCPM. This relative input does not measure free factor abundance or its lifetime.
expression_birth = delivery_sources.replace_supply(
    parts, "EIF1AX", eif1a, location="cytosol", route="fold",
    resident=True, residues=144, ncpm=216.8, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
