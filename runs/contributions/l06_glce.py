"""R-HSA-2024100, GLCE epimerises glucuronate to iduronate in the
heparan chain. l02_ext2 builds that chain and counts its GlcA end, and
l05_hs2st1 sulfates iduronate sites with PAPS, but nothing turned one
into the other: the iduronate pool had no producer and the GlcA end no
consumer beyond further elongation. GLCE is the enzyme between them.

What limits the step: the GlcA chain ends of l02_ext2, which EXT1:EXT2
elongation also consumes when it adds the next GlcNAc, so epimerisation
and elongation compete for the same residue; and the active epimerase,
supplied here. How the product is used next: iduronate sites are what
HS2ST1 sulfates at the 2-O position (l05_hs2st1), which draws on the
Golgi PAPS that the chondroitin and galactosylceramide
sulfotransferases also use and leaves the PAP that SLC35B3 antiports and
IMPAD1 clears (l06_impad1); 2-O-sulfated iduronate is what gives heparan
its growth-factor binding.

Approximation to replace: the epimerase works on an internal GlcA next
to an N-sulfated glucosamine, not on the chain end, and this cell has no
N-deacetylase/N-sulfotransferase step, so the end stands for that
residue. The reaction is also reversible in vitro; only the forward
direction is written. Both are stated rather than hidden.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ext2 import acid
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_hs2st1 import heparan
from runs.contributions.l09_turnover import Access
from runs.protein_turnover import degradation, synthesis


class UronateEpimerisation(Component):
    source = (
        "R-HSA-2024100 with PMID 11279150 and PMID 11274177 as its "
        "references, as recalled and not re-read here: the human C5 "
        "epimerase converts glucuronate to iduronate within the "
        "growing heparan chain and acts before or with 2-O "
        "sulfation. No rate is reported. Borrowed: the 1/(U T) per-"
        "enzyme Golgi turnover this cell uses for its chain-modifying "
        "transferases, as in l02_ext2 and l05_hs2st1, with a 1 U half "
        "point. Assumed: one residue per turn, the enzyme retained, "
        "and the forward direction only."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    epimerise = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                      per_cycle=[move(1, substrate, product)], publish_extent=True)


# Owned here: the active epimerase. The GlcA chain end keeps its owner
# (l02_ext2) and the iduronate sites keep l05_hs2st1.
active = golgi_stock("active_glce")
parts: tuple[Component, ...] = (
    UronateEpimerisation(enzyme=active, substrate=acid,
                         product=heparan).named("l06_glce_uronate_epimerisation"),
    Access(pool=active).named("l06_glce_active_access"),
    synthesis(active, 0 * U / T, source="Optional Golgi epimerase delivery, as for the EXT subunits."),
    degradation(active, 0.05 / T, source="Assume the 20 T Golgi lifetime used for EXT1 and EXT2."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
