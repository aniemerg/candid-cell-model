"""Nuclear UBE2D tagging ends a TGF-beta SMAD chain instead of resetting it.

Reactome R-HSA-173545 (release 99, BlackBoxEvent, nucleoplasm):
p-2S-SMAD2,3:SMAD4 recruits UBE2D1 and UBE2D3, is ubiquitinated by an
unnamed nuclear ligase and lost to the proteasome. PMID 10587642
(TGF-beta-treated cultured cells) found that receptor-phosphorylated,
nuclear Smad2 is ubiquitinated and degraded by the proteasome, with
UbcH5 family E2s. PMID 10587654 is its commentary. The evidence is
for the R-SMAD chain. No rate constant is taken from either source.

l09_smad_ube2d does this for the BMP R-SMADs. Add the two TGF-beta
forms the cell already holds: the 1:1 nuclear SMAD2:SMAD4 unit of
l07_rbpms and the 2:1 SMAD3:SMAD4 trimer of l07_smad7_pai, free of
promoter. One R-SMAD chain is tagged per event. SMAD4 returns to its
shared pool, and from the trimer the second SMAD3 returns still
phosphorylated, with the lumped opening and export the resets use.

Reuse competes for the same free complexes: intact export in
l07_rbpms and l07_smad7_pai, PPM1A with RanBP3 in l02_ranbp3 and
l07_smad3_reset, MAN1 in l04_lemd3. Those return SMAD2 or SMAD3 to
the receptor. This route does not. Both forms are absent without a
TGFBR1 pulse, so the baseline is unchanged.

Compare, at an equal receptor pulse, reporter and SERPINE1 output,
SMAD4 returned for SMAD1 pairing and nuclear slots left for DAXX,
as charged nuclear UBE2D1 varies. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_rbpms import imported as smad2_pair
from runs.contributions.l07_smad7_pai import dual as smad3_p, trimer as smad3_trimer
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_smad_ube2d import SmadDestruction
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Process
from runs.contributions.l09_ube2d1 import charged, site
from runs.contributions.l10_tgfbr1 import smad4
from runs.nuclear_inventory import cell, nucleus


class SmadTwoDestruction(Component):
    source = (
        "R-HSA-173545, PMID 10587642. The 1:1 unit holds one doubly "
        "phosphorylated SMAD2, which is tagged, and one SMAD4, which "
        "returns intact. One charged UBE2D1 discharges and its site "
        "returns. Chain length is pooled in one package. Borrowed "
        "0.25/(U T) from l09_smad_ube2d, half the PPM1A reset "
        "coefficient, an assumed ordering that puts loss behind "
        "recycling. It absorbs the unnamed E3 and UBE2D3."
    )
    pair: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * pair * charged,
                per_cycle=[spend(1, pair), move(1, charged, site), form(1, tagged),
                           form(1, partner)], publish_extent=True)


class SmadThreeDestruction(SmadDestruction):
    source = (
        "R-HSA-173545. Extend the SMAD2 observation of PMID 10587642 "
        "to SMAD3 as Reactome's set does, an assumption. One chain of "
        "the 2:1 trimer is tagged, the other returns with both "
        "phosphates beside SMAD4. Borrowed 0.25/(U T) as for SMAD2."
    )


class TgfSmadDelivery(Delivery):
    source = (
        "PMID 10587642 proteasome dependence. Borrow the shared "
        "0.5/(U T) encounter with nuclear proteasome slots."
    )


tagged2, busy2, products2, tagged3, busy3, products3 = states = tuple(
    cell.stock(nucleus, prefix + key, U)
    for key in ("smad2", "smad3")
    for prefix in ("ube2d_tagged_phospho_", "proteasome_phospho_", "peptide_equivalents_phospho_")
)
parts: tuple[Component, ...] = (
    SmadTwoDestruction(pair=smad2_pair, charged=charged, site=site, tagged=tagged2,
                       partner=smad4).named("l09_ube2d_smad2"),
    SmadThreeDestruction(trimer=smad3_trimer, charged=charged, site=site, tagged=tagged3,
                         remaining=smad3_p, partner=smad4).named("l09_ube2d_smad3"),
    TgfSmadDelivery(extracted=tagged2, available=nuclear_slots, occupied=busy2).named("l09_deliver_smad2"),
    TgfSmadDelivery(extracted=tagged3, available=nuclear_slots, occupied=busy3).named("l09_deliver_smad3"),
    Process(bound=busy2, free=nuclear_slots, products=products2).named("l09_process_smad2"),
    Process(bound=busy3, free=nuclear_slots, products=products3).named("l09_process_smad3"),
)
# Tagged, busy and products each hold one R-SMAD chain with its two
# C-terminal phosphates and one package, so that phosphate leaves with
# the peptide equivalents. Busy also withholds one nuclear slot. The
# complexes, charged UBE2D1 and slots keep the policies their owners
# already publish.
start: dict[Stock, Quantity] = dict.fromkeys(states, 0 * U)
