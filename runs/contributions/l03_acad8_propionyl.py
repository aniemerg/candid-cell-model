"""RH-31287. ACAD8 also dehydrogenates propanoyl-CoA to acryloyl-CoA.

UniProtKB 2026_04 lists RHEA:31287 for ACAD8 Q9UKU7 in mitochondria:
propanoyl-CoA with oxidized electron-transfer flavoprotein gives
acryloyl-CoA and reduced ETF (PMID 12359132, the substrate-specificity
study of the human enzyme). l03_acrylyl already runs that minor C3
branch from propionyl-CoA to 3-hydroxypropionate, but assigns the
dehydrogenation to ACADSB as an upper comparison, following PMC5959979.

Here the ACAD8 sites of l03_acad8 take the same ester, forming the same
acrylyl-CoA pool that ECHS1 hydrates and HIBCH hydrolyses in that
module. So the branch no longer rests on one enzyme, and ACAD8 given to
propionyl-CoA is ACAD8 not oxidizing isobutyryl-CoA on the valine arm
or the isoleucine C5 ester of l03_acad8_methylbutyryl.

Another component sees propionyl-CoA pulled a second way. The
carboxylase of l10_propionyl, the carnitine ester of
l03_propionylcarnitine and this branch all draw on that pool, so a
larger C3 diversion means less methylmalonyl-CoA and less succinyl-CoA
from odd chains and the branched amino acids, with the electrons going
to the shared ETF pool, ETFDH and ubiquinone rather than to NADH
through the cycle.

Rate. The Rhea entry and PMID 12359132 establish the reaction, not a
constant in these units; the paper's relative activities were not read
here. Assumed 0.04/(U U T), a fifth of the C4 encounter coefficient
that l03_acrylyl borrows for ACADSB, as for the other secondary ACAD8
substrate, because isobutyryl-CoA is the reported preferred one. Raise
it to 0.2/(U U T) for the equal-rate comparison. FAD stays bound and
the enzyme is retained. Propionyl-CoA rests at zero until a pulse, so
the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acad8 import active as acad8
from runs.contributions.l03_acads import ETFReduction
from runs.contributions.l03_acrylyl import dry
from runs.contributions.l10_etf import oxidized, radical
from runs.contributions.l10_propionyl import propionyl


class Acad8C3Entry(ETFReduction):
    source = (
        "RHEA:31287 through UniProt Q9UKU7 with PMID 12359132; no "
        "constant taken. Assumed 0.04/(U U T), a fifth of the C4 "
        "coefficient used for this branch in l03_acrylyl, for a "
        "substrate beside the preferred isobutyryl-CoA. Two "
        "one-electron ETF acceptors per chain, as in l10_etf."
    )


parts: tuple[Component, ...] = (
    Acad8C3Entry(active=acad8, donor=propionyl, enoyl=dry, oxidized=oxidized,
                 radical=radical,
                 activity=0.04 / (U * U * T)).named("l03b_acad8_propionyl_entry"),
)
# Propionyl-CoA, acrylyl-CoA, the ACAD8 sites and the ETF pools keep
# their owners' policies in l10_propionyl, l03_acrylyl, l03_acad8 and
# l10_etf. Illustrative: pulse propionyl-CoA with ACADSB at zero and
# compare 3-hydroxypropionate, methylmalonyl-CoA and ETF semiquinone.
start: dict[Stock, Quantity] = {}
