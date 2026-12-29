"""RH-20856. The low ceramide activity of NAAA, on the same site as PEA.

RHEA:20856 is N-acylsphing-4-enine + H2O = sphing-4-enine + a fatty acid.
UniProt Q02083 records it for NAAA from PMID 15655246 (Tsuboi et al. 2005,
recombinant human NAAA in HEK293 cells, abstract read): NAAA hydrolyzes
N-acylethanolamines, N-palmitoylethanolamine best, and "a very low
ceramide hydrolyzing activity was also detected". The same study found
N-lauroylethanolamine hydrolysis by acid ceramidase, places NAAA in the
choloylglycine hydrolase family and shows it is processed to a shorter
form at pH 4.5 but not at pH 7.4, which is the mature form l09_naaa uses.

l10_asah1 already runs this reaction on the lysosomal ceramide of
l09_galc with ASAH1, which is the enzyme that matters for it. What is
added is the small NAAA share and, with it, the competition the paper
implies: the second substrate did not reach the amidase step at all, so
ceramide could not slow N-palmitoylethanolamine hydrolysis and vice
versa. Both now sit in one denominator over the shared mature NAAA.

Consumers that change. Lysosomal ceramide is split one more way, so
ASAH1, and GM2A-dependent handling, see slightly less; sphingosine and
the unresolved ceramide fatty acids of l10_asah1 gain from a second
source, and through sphingosine the SK1 route of l09_sphingosine. On the
other side, ceramide now occupies NAAA, so palmitoylethanolamine
hydrolysis slows and the shared lumenal palmitate of l09_ppt1, which PPT1
and CLN5 also fill, grows more slowly. The reverse reaction, ceramide
synthesis from sphingosine, is not represented here.

Lysosomal ceramide and palmitoylethanolamine both start at zero, so the
default cell is unchanged. Supply ceramide with and without
palmitoylethanolamine and compare sphingosine, fatty acids and released
palmitate against the ASAH1-only case. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_galc import lipid as ceramide
from runs.contributions.l09_naaa import active, substrate as pea
from runs.contributions.l10_asah1 import acids, base


class NaaaCeramidase(Component):
    source = (
        "RHEA:20856, PMID 15655246: detected but very low, with no rate or "
        "Km for ceramide. Assume the same apparent affinity as PEA on this "
        "site, so the 0.25 U half response of l09_naaa is reused and the "
        "whole difference sits in turnover, at one hundredth of the amidase "
        "rate. That 1% is the trace-branch figure l10_asah1 assumes for its "
        "own minor substrate, not a measurement. Mixed chain lengths, so the "
        "acyl product joins the unresolved fatty acids of l10_asah1 rather "
        "than the palmitate pool. Water buffered and the lumen held acidic, "
        "as in l09_naaa."
    )
    enzyme: Stock = reads_amount(U)
    ceramide: Stock = reads_amount(U)
    amide: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    acids: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    relative = parameter(0.01, nonnegative=True)
    hydrolyze = cycle(
        rate=relative * turnover * enzyme * ceramide / (half + ceramide + amide),
        per_cycle=[move(1, ceramide, acids), form(1, base)], publish_extent=True,
    )


# Mature NAAA is read and kept. Lysosomal ceramide takes its policy in
# l09_galc, where this draw was added, and the products are l10_asah1's.
parts: tuple[Component, ...] = (
    NaaaCeramidase(enzyme=active, ceramide=ceramide, amide=pea, base=base,
                   acids=acids).named("l09_naaa_ceramidase"),
)
start: dict[Stock, Quantity] = {}
