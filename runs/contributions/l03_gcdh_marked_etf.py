"""GP-Q92947-0033539. GCDH also hands electrons to methylated ETF, less well.

PMID 25416781 (Rhein, Falnes and colleagues 2015, abstract read; the
primary evidence behind this GCDH annotation): METTL20, now ETFB-KMT,
trimethylates Lys200 and Lys203 of the ETF beta subunit, residues that
overlap the recognition loop through which ETF meets its dehydrogenases,
and methylation "reduced its ability to receive electrons from the
medium chain acyl-CoA dehydrogenase and the glutaryl-CoA dehydrogenase".

l03_etfbkmt makes the methylated ETF and follows it through MCAD only,
noting that it avoided inferring other donors' response from the MCAD
experiment. The abstract names GCDH alongside MCAD, so the glutaryl-CoA
arm is supported directly and is added here. Without it, methylated ETF
was invisible to GCDH and lysine-derived glutaryl-CoA could not use it.

Another component sees the same electrons reach ETFDH and the quinone
pool through the methylated carrier, so writer activity now reduces, but
does not abolish, flux from lysine and tryptophan carbon to crotonyl-CoA
and the respiratory chain. Methylated and unmethylated ETF compete for
one GCDH pool, and glutaryl-CoA is drawn by both arms. The writer is an
optional pulse that starts at zero in l03_etfbkmt, so the default cell
is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acaa2 import crotonyl
from runs.contributions.l03_dhtkd1 import glutaryl
from runs.contributions.l03_etfbkmt import marked, radical
from runs.contributions.l03_gcdh import GlutarylOxidation, active, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2


class MarkedAcceptorOxidation(GlutarylOxidation):
    source = (
        "PMID 25416781 reports reduced transfer to the methylated "
        "carrier without a rate. Halve the 1.6/T turnover of l03_gcdh, "
        "the same sensitivity case l03_etfbkmt chose for MCAD. Keep its "
        "measured glutaryl-CoA Km and glutaconyl-CoA inhibition, and "
        "the 2 U ETF midpoint, all borrowed unchanged."
    )


parts: tuple[Component, ...] = (
    MarkedAcceptorOxidation(active=active, substrate=glutaryl, product=crotonyl,
                            competitor=free, gas=co2, oxidant=marked, reduced=radical,
                            turnover=0.8 / T).named("l03_gcdh_marked_etf_oxidation"),
    # Glutaryl-CoA is now drawn by both GCDH arms; l03_dhtkd1 owns the stock
    # and declares no policy of its own.
    Access(pool=glutaryl).named("l03_matrix_glutaryl_coa_access"),
)
# Methylated ETF keeps its policy with its owner in l03_etfbkmt, which this
# change gives a second draw. Illustrative: pulse the writer with lysine
# carbon flowing and compare crotonyl-CoA and ubiquinol with and without it.
start: dict[Stock, Quantity] = {}
