"""RH-48256. ACAD8 also oxidizes the isoleucine C5 ester to tiglyl-CoA.

UniProtKB 2026_04 lists RHEA:48256 for ACAD8 Q9UKU7 in mitochondria:
(2S)-2-methylbutanoyl-CoA with oxidized electron-transfer flavoprotein
gives (2E)-2-methylbut-2-enoyl-CoA, tiglyl-CoA, and reduced ETF
(PMIDs 11013134 and 12359132). l03_acad8 runs that enzyme on its main
substrate, isobutyryl-CoA from the valine branch, and l11_acadsb runs
ACADSB on the isoleucine ester, each with its own enzyme stock.

The second substrate of ACAD8 was missing. Here the same FAD-loaded
ACAD8 sites also take the 2-methylbutanoyl-CoA that l03_ile_dbt makes
on the BCKDH arm, forming the existing tiglyl-CoA pool that ECHS1
hydrates on the way to the ACAT1 step of l03_isoleucine_split, and
reducing two ETF to semiquinone as every dehydrogenase here does.

Another component sees the isoleucine branch stop depending on ACADSB
alone, and sees the two branches couple through one enzyme: ACAD8 given
to the C5 ester is ACAD8 not oxidizing isobutyryl-CoA toward the HIBCH
and methacrylyl route of l03_acad8, l03_hibch and l03_kmea. Both limbs
and the glycine conjugation of l03_methylbutyrylglycine now draw on the
same ester, and the extra electrons reach the shared ETF pool, ETFDH
and the quinone pool.

Rate. The Rhea entry and the cited papers establish the reaction, not a
constant in these units. Assumed: a fifth of the 0.2/(U U T) ETF
encounter coefficient that l11_acadsb borrows from MCAD, because
isobutyryl-CoA is the reported preferred substrate of ACAD8; raise it
to the full value for the equal-rate comparison. FAD stays bound, the
enzyme is retained, and no stereochemical preference beyond the (2S)
substrate of the entry is claimed. The ester starts empty in
l11_acadsb, so the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_acad8 import active as acad8
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l11_acadsb import precursor, tiglyl


class MethylbutyrylOxidation(Component):
    source = (
        "RHEA:48256 through UniProt Q9UKU7, with PMIDs 11013134 and "
        "12359132; no constant in these units. Assumed 0.04/(U U T), a "
        "fifth of the MCAD encounter coefficient that l11_acadsb uses "
        "for the same ester, for a substrate beside the preferred "
        "isobutyryl-CoA. Two one-electron ETF acceptors per chain, as "
        "in l10_etf. The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidation = parameter(0.04 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=oxidation * enzyme * substrate * acceptor,
        per_cycle=[move(1, substrate, product), move(2, acceptor, reduced)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    MethylbutyrylOxidation(enzyme=acad8, substrate=precursor, product=tiglyl,
                           acceptor=oxidized,
                           reduced=radical).named("l03b_acad8_methylbutyryl_oxidation"),
)
# The ester, tiglyl-CoA, the ACAD8 sites and the ETF pools keep their
# owners' policies in l11_acadsb, l03_acad8 and l10_etf. Illustrative:
# run an isoleucine pulse with ACADSB at zero and compare tiglyl-CoA,
# the hydrated C5 product and isobutyryl-CoA oxidation.
start: dict[Stock, Quantity] = {}
