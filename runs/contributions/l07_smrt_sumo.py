"""Partition the SMRT-HDAC3 pulse by SUMO1 on NCOR2.

R-HSA-3927886 infers reduced NCOR2 repression from mouse. Represent
this as a limiting case where tagged SMRT cannot capture the RARB2
receptor. This extrapolation concerns SMRT, not SUMO on the receptor.
Preserve free HDAC3 deacetylation and PP4 access to S424. No inference
of altered catalytic activity. Compare conjugation on and off at
partial RAR permissiveness with the same active SMRT-HDAC3 pulse.

Each transfer returns UBC9 and retains one SUMO1 even after phosphate
release. Include both new forms in the HDAC3 balance. The existing
bound cohort must dissociate before conjugation. No deconjugation
within this pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_pp4 as pp
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class SMRTConjugation(DNMT1Conjugation):
    source = "R-HSA-3927886. Borrow 1/(U T) transfer from SUMO1-loaded UBC9."


class ModifiedHDAC3(pp.Hdac3Pulse):
    source = "Match l07_pp4 effective K27 turnover and PP4 reset coefficients for the tagged pool."


active = cell.stock(nucleus, "sumo1_smrt_hdac3_s424p", U)
inactive = cell.stock(nucleus, "sumo1_smrt_hdac3_dephosphorylated", U)
start: dict[Stock, Quantity] = {active: 0 * U, inactive: 0 * U}
parts: tuple[Component, ...] = (
    SMRTConjugation(loaded=charged, spent=free, reader=pp.hdac3_p, modified=active),
    ModifiedHDAC3(phosphatase=pp.r1_pool, active=active, dephosphorylated=inactive,
                  phosphate=pp.released, substrate=acetylated, product=unmarked),
)
