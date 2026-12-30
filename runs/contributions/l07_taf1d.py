"""TAF1D supply links TAF1B acetylation to SL1 and TBP allocation.

Q9H5J8, PMID 17318177. Cellular TAFI41 depletion reduces promoter
SL1, Pol I and pre-rRNA output. Resolve one TAF1D per functional
set. Use matched TAF1B/C units with permissive TAF1C and extend the
existing mitotic exit PCAF law to incoming TAF1B (PMC4449194).
Acetylation before TAF1D capture is a bookkeeping choice. Neither
a stable B/C intermediate nor acetylation-specific D binding inferred.

Replace the TAF1B/C/D input of l07_taf1a with matched B/C and free D
pulses. At fixed TAF1A and UBTF sites compare limiting and equal D
for 47S production and TBP left for TFIID. Hold new preformed inputs
outside loaded positions. Each completed B/C set costs two donors and
returns two CoA. Count D once in each completed set through promoter
retention. No extra promoter, Pol I or independent SL1 supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l04_sl1_return import RestoreAcetyl, writer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_taf1a import rest, Sl1Contact
from runs.nuclear_inventory import cell, nucleus


factor, plain, mono, double = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_taf1d", "sl1_taf1b_c", "sl1_taf1b_ac1_c", "sl1_taf1b_ac2_c",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    pt.synthesis(factor, 0 * U / T, source="Optional nuclear TAF1D pulse."),
    pt.degradation(factor, 0.05 / T, source="Assume 20 T free lifetime, protect retained units."),
    *(RestoreAcetyl(enzyme=writer.pcaf, substrate=x, product=y, donor=writer.s.acetyl_coa,
                    spent=writer.s.coa).named(f"taf1bc_ac_{i}")
      for i, (x, y) in enumerate(((plain, mono), (mono, double)))),
    Sl1Contact(scaffold=double, partner=factor, assembled=rest).named("sl1_taf1d"),
    RemodelerAccess(pool=factor).named("taf1d_access"),
    RemodelerAccess(pool=rest).named("sl1_taf1bcd_access"),
)


# TAF1D (UniProt Q9H5J8, GO:0005668) supplies the nucleus pool read by Sl1Contact.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TAF1D", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
