"""R-HSA-5227490, PMID 17355984 and doi:10.1038/ng1010z.
Represent one local CpG on wrapped rDNA in an optional deacetylated
H3K9me2 context. Only supply accessible promoter RNA in that context.
Assume pRNA presentation on a wrapped site and recruitment of one
DNMT3B by a NoRC-associated triplex. HDAC activity is resolved in l04_norc_hdac.
No sequence or copy specificity. Capture a pre-equipped slot with UBF
access blocked, leaving the promoter unavailable to SL1 reloading.

Model first methyl transfer here. See l04_rdna_mbd2 for maintenance. Assume reversal
slower than the pulse. Compare free DNMT3B, DNA methylation and SAH
at fixed wrapped sites with and without promoter RNA. Count held and
marked with promoters, held with pRNA, NoRC and DNMT3B. Each mark
consumes one SAM and produces one SAH.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_norc as norc, l12_dnmt3b as writer
from runs.contributions.l09_turnover import Access
from runs.contributions.l04_norc_hdac import licensed
from runs.nuclear_inventory import cell, nucleus


class PromoterModification(Component):
    source = (
        "Assume concerted 1 T recruitment at unit partners, 2 T "
        "unproductive residence and DNMT3B unit-site transfer scale."
    )
    remodeler: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    guide: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * remodeler * site * guide * enzyme,
                 per_cycle=[move(1, site, held), spend(1, guide), spend(1, enzyme), spend(1, remodeler)])
    detach = cycle(rate=off * held,
                   per_cycle=[move(1, held, site), form(1, guide), form(1, enzyme), form(1, remodeler)])
    write = cycle(rate=writer.initial.activity * held * donor * (1 * U),
                  per_cycle=[move(1, held, marked), move(1, donor, spent), form(1, guide),
                             form(1, enzyme), form(1, remodeler)], publish_extent=True)


guide, held, marked = (
    cell.stock(nucleus, name, U) for name in
    ("rdna_prna_licensed", "norc_dnmt3b_prna_rdna", "rdna_cpg_once")
)
parts: tuple[Component, ...] = (
    Access(pool=norc.active).named("norc_prna_access"),
    Access(pool=held).named("rdna_dnmt3b_access"),
    PromoterModification(remodeler=norc.active, site=licensed, guide=guide, enzyme=writer.b,
                         held=held, marked=marked, donor=writer.sam, spent=writer.sah),
)
start: dict[Stock, Quantity] = {guide: 0 * U, held: 0 * U, marked: 0 * U}
