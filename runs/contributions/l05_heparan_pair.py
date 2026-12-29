"""MAR07233. Human HGSNAT PMC11357348 and Essentials of
Glycobiology NBK453095 support sequential processing. For an
optional longer cohort specify GlcNS-IdoA2S-GlcNS from the
nonreducing end. Exclude 6-O-sulfation here. Track the first
sugar separately so its removal exposes exactly the known IDS
substrate without assigning a structure to generic NAGLU remnants.
Completion through the second NAGLU uses two cytosolic acetyl-CoA
and returns two CoA, two GlcNAc, three sulfate and one iduronate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l09_sgsh as hs
from runs.contributions.l02_idua import cap
from runs.contributions.l02_gns import lysosome, lumen, naglu
from runs.nuclear_inventory import cell


class ExposeIduronate(Component):
    source = (
        "Assume dilute terminal sugar cohorts at the same 1/(U T) "
        "NAGLU clearance as l02_gns and common SGSH/HGSNAT rates. "
        "Water and lysosomal protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    shorter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    trim = cycle(rate=cleavage * enzyme * chain,
                 per_cycle=[move(1, chain, shorter), form(1, released)], publish_extent=True)


sulfated, exposed, acetylated = (
    cell.stock(lysosome, "hs_" + end + "_idoa2s_glcns", U)
    for end in ("glcns", "glcn", "glcnac")
)
parts: tuple[Component, ...] = (
    hs.HeparanProcessing(sulfatase=hs.sgsh, transferase=hs.hgsnat, sulfated=sulfated,
                         sulfate=hs.sulfate, exposed=exposed, acetylated=acetylated,
                         acetyl_coa=hs.donor, spent=hs.coa).named("hs_first_of_two"),
    ExposeIduronate(enzyme=naglu, chain=acetylated, shorter=cap, released=lumen),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sulfated, exposed, acetylated)}
