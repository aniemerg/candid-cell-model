"""RH-43456. ACADS and IVD also take pentanoyl-CoA, beside ACADSB.

UniProtKB 2026_04 lists RHEA:43456, pentanoyl-CoA with oxidized
electron-transfer flavoprotein giving (2E)-pentenoyl-CoA and reduced
ETF, for two matrix enzymes of this cell: ACADS P16219 (PMID 11134486)
and IVD P26440 (PMID 7640268). l03_odd_chain assigned the C5 round of
odd-chain oxidation to ACADSB alone, following Human-GEM MAR03202, and
says so: "no second SCAD flux".

This is the alternative-catalyst resolution. Here the same C5 ester is
also oxidized by the ACADS sites of l03_acads and the IVD sites of
l08_ivd, each with its own enzyme stock and each reducing two ETF to
semiquinone, as every acyl-CoA dehydrogenase in this cell does.

Another component sees the C5 round stop depending on one enzyme.
Odd-chain oxidation continues toward propionyl-CoA and the carboxylase
of l10_propionyl when ACADSB is short, while the extra demand falls on
the shared oxidized ETF that MCAD, IVD on isovaleryl-CoA, ACAD8, D2HGDH
and the other odd chains draw on, and so on ETFDH and the quinone pool.
The two added limbs also take their enzymes away from their own main
substrates, butyryl-CoA for ACADS and isovaleryl-CoA for IVD, through
the same enzyme amounts.

Rates. The Rhea entry and the cited papers establish the reaction for
each enzyme but give no constant for this substrate in these units.
Assumed: each limb runs at a fifth of the 0.2/(U U T) ETF encounter
coefficient that l10_etf uses for MCAD and that l03_odd_chain borrows
for ACADSB, because both are reported as accepting C5 beside their
preferred chains. Raise either to the full value for the equal-rate
comparison. No stereochemistry or chain preference beyond that.

Heptadecanoyl-CoA, the only source of the C5 ester here, starts empty,
so the default cell is unchanged. Chains are conserved: one ester
becomes one enoyl ester per event, and the enzymes are retained.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acads import C4Entry, active as acads
from runs.contributions.l03_odd_chain import c5_enoyl, pentanoyl
from runs.contributions.l08_ivd import active as ivd
from runs.contributions.l10_etf import oxidized, radical


class PentanoylEntry(C4Entry):
    source = (
        "RHEA:43456 through UniProt, with PMID 11134486 for ACADS and "
        "PMID 7640268 for IVD; neither constant is in these units. "
        "Assumed 0.04/(U U T), a fifth of the MCAD and ACADSB encounter "
        "coefficient, for a substrate each enzyme accepts beside its "
        "own. Two one-electron ETF acceptors per chain, as in l10_etf. "
        "FAD stays bound and the enzyme is retained."
    )


parts: tuple[Component, ...] = (
    PentanoylEntry(active=acads, donor=pentanoyl, enoyl=c5_enoyl, oxidized=oxidized,
                   radical=radical, activity=0.04 / (U * U * T)).named("l03b_acads_pentanoyl_entry"),
    PentanoylEntry(active=ivd, donor=pentanoyl, enoyl=c5_enoyl, oxidized=oxidized,
                   radical=radical, activity=0.04 / (U * U * T)).named("l03b_ivd_pentanoyl_entry"),
)
# Pentanoyl-CoA, the C5 enoyl pool, both enzymes and the ETF pools keep
# their owners' policies in l03_odd_chain, l03_acads, l08_ivd and
# l10_etf. Illustrative: run a heptadecanoyl-CoA pulse with ACADSB at
# zero and compare propionyl-CoA and ETF semiquinone.
start: dict[Stock, Quantity] = {}
