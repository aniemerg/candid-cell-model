"""Human-GEM MAR00774 supplies the net balance. Trace a conditional
matrix heptadecanoyl-CoA cohort without assigning a source transporter.
Use chain ranges rather than assigning every round to MCAD. GeneReviews
NBK6816 gives C14-C20 for VLCAD. At C13 approximate overlapping
specificities by the longer-chain enzyme. At C5 select human
ACADSB per MAR03202. P45954 PMID 10832746 supports short
straight-chain activity. Assume the same dilute ETF coefficient
for pentanoyl as for the other odd chains, with no second SCAD flux.
Use existing matrix FAD-loaded sites and ETF, not free FADH2.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_long_chain import LongHydroxyTransfer, LongSplit, sites
from runs.contributions.l03_slc25a20 import vlcad
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import propionyl
from runs.contributions.l11_acadsb import active as acadsb
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OddEntry(ref.ETFReduction):
    source = "Borrow the common C4/C8/C16 unit access scale, ignoring mixed chain occupancy."


class OddMiddle(ref.MediumChainOxidation):
    source = "Borrow the C6 ECHS1 and HADH dilute coefficients for straight C5-C11."


class OddSplit(ref.Thiolysis):
    source = "Assume ACAA2 accepts C5-C11 at the C6 rate. Each transfer releases one acetyl-CoA."


chains = {3: propionyl}
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for size, label in (
    (5, "pentanoyl"), (7, "heptanoyl"), (9, "nonanoyl"), (11, "undecanoyl"),
    (13, "tridecanoyl"), (15, "pentadecanoyl"), (17, "heptadecanoyl"),
):
    chains[size] = cell.stock(matrix, label + "_coa", U)
    enoyl, hydroxy, keto = (
        cell.stock(matrix, f"{group}_c{size}_coa", U)
        for group in ("trans_2_enoyl", "hydroxy_3s", "oxo_3")
    )
    if size == 17:
        c17_enoyl = enoyl
    if size == 5:
        # Named so l03_pentanoyl_alternatives can reach the C5 pools.
        c5_enoyl = enoyl
    start.update({s: 0 * U for s in (chains[size], enoyl, hydroxy, keto)})
    long_chain = size >= 13
    entry = vlcad if long_chain else acadsb if size == 5 else ref.mcad
    middle = (
        LongHydroxyTransfer(enzyme=sites, enoyl=enoyl, hydroxy=hydroxy, keto=keto,
                            nad=ref.nad, nadh=ref.nadh)
        if long_chain else
        OddMiddle(hydratase=ref.echs1, enzyme=ref.hadh, enoyl=enoyl, hydroxy=hydroxy,
                  keto=keto, oxidized=ref.nad, reduced=ref.nadh)
    )
    split = LongSplit if long_chain else OddSplit
    parts += (
        OddEntry(active=entry, donor=chains[size], enoyl=enoyl, oxidized=ref.oxidized,
                 radical=ref.radical).named(f"odd_c{size}_entry"),
        middle.named(f"odd_c{size}_middle"),
        split(enzyme=sites if long_chain else ref.acaa2, c8=keto, free=ref.coa,
              c6=chains[size - 2], c2=ref.acetyl_coa).named(f"odd_c{size}_split"),
    )
pentanoyl = chains[5]
parts += (
    # ACADSB here and the ACADS and IVD limbs of l03_pentanoyl_alternatives
    # all draw on pentanoyl-CoA.
    Access(pool=pentanoyl).named("l03b_matrix_pentanoyl_access"),
)
# Compare ETF availability at fixed chains[17]. Full passage consumes
# seven CoA, reduces fourteen ETF and seven NAD+, and supplies seven
# C2 to citrate synthase plus one C3 to propionyl-CoA carboxylase.
