"""Hold FLCN-FNIP inactive on resting Rags until SLC38A9 displaces it.

PMID 31672913, reconstituted human lysosomal folliculin complex (LFC):
FLCN-FNIP2, Ragulator and RagA-GDP:RagC-GTP, the starved state. RagC GAP
activity is inhibited because the catalytic arginine of FLCN sits away
from the RagC nucleotide. Disassembly releases the activity. PMID 32868926:
the cytoplasmic tail of human SLC38A9 destabilizes the LFC and triggers
the GAP activity toward RagC. It is seen bound to Rag-Ragulator both
before and after RagC hydrolysis.

The cell had one always active GAP pool (l11_rragc) and arginine-dependent
SLC38A9 exchange on RagA (l10_slc38a9_raga). Connect them. The LFC takes
GAP, Ragulator and one resting heterodimer. Arginine-bound SLC38A9 takes
the heterodimer over, which leaves GAP and RagC-GTP to react in l11_rragc
and puts the RagA/B-GDP arm in the existing exchange complex. So lumenal
arginine now raises both arms that recruit mTORC1.

Lysosomal arginine starts at zero, so this lowers free GAP, RagC-GDP and
mTORC1 recruitment in the default cell. While held, GAP is also withheld
from RagD (l09_rragd) and Ragulator from ARL5B and from RagC-GTP ejection.
Compare arginine on and off, and formation switched off, at fixed GATOR1.
Implemented from the equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gator import gdp as rag_ab_gdp
from runs.contributions.l09_ppt1 import carrier
from runs.contributions.l09_tm4sf5 import lumen as arginine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_slc38a9_raga import held as exchanging
from runs.contributions.l11_arl5b import gef as ragulator
from runs.contributions.l11_rragc import gap, gtp as rag_c_gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolliculinCheckpoint(Component):
    source = (
        "PMIDs 31672913 and 32868926 give composition, inhibition and "
        "direction, no rate transferred. The two Rag arms are marginals of "
        "one 1 U cohort, so estimate resting pairs as A/B-GDP times C-GTP "
        "over 1 U, as l11_rragc does for active pairs, and remove one of "
        "each per complex. Assume 1/(U2 T) assembly, 5 T unaided residence "
        "and 1/(U T) displacement with the 1 U arginine half response of "
        "l10_slc38a9_raga. Arginine is read and not consumed. FNIP1 and "
        "FNIP2 stay pooled in the GAP stock although only FNIP2 was used."
    )
    gap: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    ab_gdp: Stock = reads_amount(U)
    c_gtp: Stock = reads_amount(U)
    locked: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    arginine: Stock = reads_amount(U)
    exchanging: Stock = reads_amount(U)
    cohort = parameter(1 * U, within=(0.001, 1000))
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.2 / T, nonnegative=True)
    displacement = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    lock = cycle(
        rate=assembly * gap * scaffold * ab_gdp * c_gtp / cohort,
        per_cycle=[spend(1, gap), spend(1, scaffold), spend(1, ab_gdp), spend(1, c_gtp),
                   form(1, locked)],
        publish_extent=True,
    )
    fall_apart = cycle(
        rate=escape * locked,
        per_cycle=[spend(1, locked), form(1, gap), form(1, scaffold), form(1, ab_gdp),
                   form(1, c_gtp)],
    )
    displace = cycle(
        rate=displacement * carrier * locked * arginine / (half + arginine),
        per_cycle=[spend(1, locked), spend(1, carrier), form(1, gap), form(1, scaffold),
                   form(1, c_gtp), form(1, exchanging)],
        publish_extent=True,
    )


# Cytosol stands for the cytoplasmic face of the lysosome, as in l06_gator.
locked = cell.stock(cytosol, "lysosomal_folliculin_complex", U)
# GAP, both Rag arms, Ragulator and SLC38A9 keep the policies of l09_rragd,
# l09_raga, l11_sh3bp4, l11_arl5b and l09_tm4sf5.
parts: tuple[Component, ...] = (
    FolliculinCheckpoint(
        gap=gap, scaffold=ragulator, ab_gdp=rag_ab_gdp, c_gtp=rag_c_gtp, locked=locked,
        carrier=carrier, arginine=arginine, exchanging=exchanging,
    ).named("l09_flcn_checkpoint"),
    Access(pool=locked).named("l09_folliculin_complex_access"),
)
# Count one GAP, one Ragulator and one heterodimer in each locked complex.
start: dict[Stock, Quantity] = {locked: 0 * U}
