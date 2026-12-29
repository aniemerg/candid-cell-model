"""NSF pulls PICK1 off endosomal GluA2 so the receptor can return.

At matched GluA2 entry and PICK1 vary active NSF or ATP. Compare the
PICK1-retained endosomal receptor, local surface return and sodium
entry, and the PICK1 left for ER sorting. Each disassembly frees one
receptor and one PICK1 and spends one pooled ATP unit. NSF is retained
and is the same hexamer pool that resets SNARE sets.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.contributions.l11_pick1 import retained
from runs.contributions.l12_dnm3 import internal
from runs.contributions.l12_rab39b import adaptor as pick1


class PickDisassembly(Component):
    source = (
        "R-HSA-416985 catalyst NSF P46459, regulator PICK1 Q9NRD5. "
        "PMID 11931741 (measured, in vitro with ATPgammaS and in "
        "hippocampal neurons): GluR2, PICK1, NSF and alpha/beta-SNAPs "
        "form a complex, NSF ATPase activity disrupts the PICK1-GluR2 "
        "interaction as it does SNARE complexes, and this underlies "
        "NSF stabilization of synaptic AMPA receptors. PMID 16055064 "
        "PICK1 and ABP/GRIP both bind the GluR2 tail. Act on the "
        "l11_pick1 retained endosomal pair, freeing the receptor to "
        "the l12_dnm3 return and PICK1 to its shared pool. Read the "
        "shared l11_cog active NSF hexamer as a retained catalyst "
        "with the SnareReuse law, linear in ATP with one pooled ATP "
        "unit per disassembly and SNAPs implicit. The earlier 0.5/T "
        "escape in l11_pick1 averaged over NSF. Split it, assumed: "
        "0.1/T spontaneous there and 0.4/(U U T) here, so the total "
        "is unchanged at 1 U NSF and 1 U ATP. GRIP1 anchoring after "
        "return is not resolved. Hepatocyte NSF half-lives 73.213 and "
        "76.476 h (PMID 29449567 Data 2 row 3102) are not mapped to "
        "T. l11_cog holds the hexamer amount fixed."
    )
    nsf: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    free = cycle(rate=activity * nsf * held * atp,
                 per_cycle=[move(1, held, partner), form(1, receptor),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)


parts: tuple[Component, ...] = (
    PickDisassembly(nsf=nsf, held=retained, partner=pick1, receptor=internal,
                    atp=atp_c, adp=adp_c, pi=phosphate_c).named("l11_nsf_glua2_pick1_disassembly"),
)
# No new stock. The retained pair and its policy stay with l11_pick1.
start: dict[Stock, Quantity] = {}
