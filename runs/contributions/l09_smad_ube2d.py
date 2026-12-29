"""Nuclear UBE2D1 tagging removes BMP R-SMAD chains instead of recycling them.

Reactome R-HSA-201425 (release 99, BlackBoxEvent, nucleoplasm):
p-2S-SMAD1/5/8:SMAD4 is ubiquitinated and lost to the proteasome. The
catalyst set holds only the E2s UBE2D1 and UBE2D3 and names no E3.
PMID 11571290 reports Smad1 ubiquitination and proteasomal targeting
after BMP type I receptor activation, with antizyme and the proteasome
subunit HsN3 (PSMB4) taking part. PMID 10587654 comments on nuclear
Smad2 loss with UbcH5 E2s (doi:10.1038/70258), a TGF-beta observation
borrowed here for the R-SMAD class. No rate was measured in these.

Select nuclear UBE2D1 (P51668) because its charged pool exists. The
same charged sites serve UHRF1 H3 transfer, and the nuclear proteasome
slots serve DAXX and SKI. Apply to the SMAD1, SMAD5 and SMAD9 mixed
trimers free of CBP, SKI or DNA partners. Reuse by l07_smad.leave and
the PPM1A and SCP resets competes for the same trimers.

Compare, at equal receptor input, CBP capture in l07_smad, returned
SMAD1 through l08_ranbp3l and H3 marks as nuclear donor packages vary.
Implemented without execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l07_smad as one, l07_smad9 as nine, l09_smad5 as five, l09_spop as n
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Process
from runs.contributions.l09_ube2d1 import charged, site
from runs.nuclear_inventory import cell, nucleus


class SmadDestruction(Component):
    source = (
        "R-HSA-201425, PMID 11571290. Reactome consumes the whole "
        "complex. The evidence shows R-SMAD ubiquitination, so "
        "assume one chain is tagged per event and the other chain "
        "and SMAD4 return intact, with the lumped dissociation and "
        "export used by the SCP reset in l07_ctdsp2. One charged "
        "UBE2D1 discharges per tagged chain and its site returns. "
        "Chain length is pooled in one package. Assumed 0.25/(U T): "
        "half the PPM1A and SCP reset coefficient, placing loss "
        "behind recycling at matched enzyme. It absorbs the "
        "unidentified E3 and UBE2D3. Replaceable."
    )
    trimer: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * trimer * charged,
                per_cycle=[spend(1, trimer), move(1, charged, site), form(1, tagged),
                           form(1, remaining), form(1, partner)], publish_extent=True)


class SmadDelivery(Delivery):
    source = (
        "PMID 11571290. Borrow the shared 0.5/(U T) encounter with "
        "nuclear proteasome slots. Antizyme and HsN3 targeting are "
        "pooled in this coefficient and not resolved as stocks."
    )


steps: list[Component] = []
start: dict[Stock, Quantity] = {}
for key, trimer, remaining in (
    ("smad1", one.heterotrimer, one.smad1_p),
    ("smad5", five.trimer, five.marked),
    ("smad9", nine.trimer, nine.marked),
):
    tagged, busy, products = states = tuple(cell.stock(nucleus, prefix + key, U) for prefix in (
        "ube2d_tagged_phospho_", "proteasome_phospho_", "peptide_equivalents_phospho_"))
    start.update(dict.fromkeys(states, 0 * U))
    steps.extend((
        SmadDestruction(trimer=trimer, charged=charged, site=site, tagged=tagged,
                        remaining=remaining, partner=one.smad4).named("l09b_ube2d_" + key),
        SmadDelivery(extracted=tagged, available=n.nuclear_slots, occupied=busy).named("l09b_deliver_" + key),
        Process(bound=busy, free=n.nuclear_slots, products=products).named("l09b_process_" + key),
    ))
# Each trimer holds two R-SMAD and one SMAD4. Tagged, busy and products
# each hold one R-SMAD chain with its two C-terminal phosphates and one
# package, so that phosphate leaves with the peptide equivalents. Busy
# also withholds one nuclear proteasome slot. Trimers, charged UBE2D1
# and slots keep the policies already published for them.
parts: tuple[Component, ...] = tuple(steps)
