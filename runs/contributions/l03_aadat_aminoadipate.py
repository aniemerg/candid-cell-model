"""GP-Q9UDR5-0019477. AADAT passes lysine carbon from aminoadipate to DHTKD1.

PMID 10775527 (Sacksteder 2000, abstract read) identified human AASS as
the bifunctional enzyme that catalyses the first two steps of lysine
degradation, which l03_aass carries: lysine to saccharopine and on to
allysine, the 2-aminoadipate semialdehyde. l11_aldh7a1 oxidizes that
aldehyde to L-2-aminoadipate. There the pathway stopped: matrix
2-aminoadipate had no consumer, and the 2-oxoadipate that l03_dhtkd1
decarboxylates to glutaryl-CoA had no source, so the lysine route and
the oxoadipate dehydrogenase were two disconnected halves.

The step between them is AADAT, the mitochondrial enzyme of l03_aadat,
whose kynurenine and glyoxylate limbs are already there. UniProt Q8N5Z0
(2026_04, read) names it kynurenine/alpha-aminoadipate aminotransferase
and gives L-2-aminoadipate + 2-oxoglutarate = 2-oxoadipate +
L-glutamate (RHEA:12601, EC 2.6.1.39, PMIDs 12126930 and 18620547,
physiological direction left to right), with PLP as cofactor, and
places the step as 4 of 6 in glutaryl-CoA formation from lysine.

Here that limb uses the same active AADAT, so kynurenate formation and
lysine catabolism compete for one enzyme and for matrix 2-oxoglutarate.
Another component sees lysine carbon reach glutaryl-CoA through
l03_dhtkd1 and GCDH for the first time, and each transfer returns one
glutamate to the EARS2 and GLUD pools while taking one 2-oxoglutarate
from the cycle.

Carbon and nitrogen balance: one aminoadipate consumed per oxoadipate
formed, and the amino group leaves on glutamate. The reverse limb with
kynurenine (RHEA:70047, by similarity to the rat enzyme) is not added.
Lysine starts at zero in l03_aass, so the default cell is unchanged.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_aadat import active
from runs.contributions.l03_dhtkd1 import substrate as oxoadipate
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.contributions.l11_aldh7a1 import aminoacid
from runs.contributions.l09_turnover import Access


class AminoadipateTransfer(Component):
    source = (
        "Measured, PMID 18620547 through UniProt Q8N5Z0: Km 0.9 mM for "
        "aminoadipate, 4.7 mM for kynurenine and 1.2 mM for "
        "2-oxoglutarate, with kynurenine transamination competitively "
        "inhibited by aminoadipate. At the 100 micromolar/U convention "
        "of l03_aass those are 9, 47 and 12 U, far above the pools "
        "here, so the dilute bilinear law of l03_aadat applies to both "
        "substrates and their competition for the site is negligible. "
        "Assumed: comparable maximal rates for the two donors, so the "
        "dilute coefficient scales inversely with Km, giving 4.7/0.9 "
        "times the 0.5/(U U T) kynurenine coefficient, 2.6/(U U T). "
        "PLP occupancy stays inside the active enzyme stock, as in "
        "l03_aadat. Catalyst retained."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    activity = parameter(2.6 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * donor * acceptor,
                     per_cycle=[move(1, donor, keto), move(1, acceptor, amino)],
                     publish_extent=True)


parts: tuple[Component, ...] = (
    AminoadipateTransfer(enzyme=active, donor=aminoacid, acceptor=alpha_ketoglutarate,
                         keto=oxoadipate, amino=glutamate).named("l03b_aadat_aminoadipate_transfer"),
    Access(pool=aminoacid).named("l03b_matrix_aminoadipate_access"),
)
# 2-oxoglutarate, glutamate, 2-oxoadipate and the enzyme keep their
# owners' policies in l01_nit2, l03_ears2, l03_dhtkd1 and l03_aadat.
# Illustrative: pulse matrix lysine and compare kynurenate output,
# glutaryl-CoA and NADH with and without this limb.
start: dict[Stock, Quantity] = {}
