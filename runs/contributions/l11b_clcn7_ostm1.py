"""Build the 2:2 ClC-7/Ostm1 exchanger from its chains, with the
mutual-stability result that makes the beta subunit the limit.

CPX-6321 (Complex Portal, human, ECO:0000353) is the CLCN7-OSTM1 chloride
channel complex: two CLCN7 P51798 and two OSTM1 Q86WC4. The transport it
performs is already in this cell -- l09_clcn7 runs the lysosomal
2 Cl- per 1 H+ exchange, moving two chloride into the lumen and one
proton out per cycle -- but its conducting sites were supplied as a
finished insertion pulse, so nothing showed what the complex is built
from or why the beta subunit matters.

Which component is limiting. OSTM1, and the evidence is unusually
specific. PMID 16525474 (Lange, Wartosch, Jentsch and Fuhrmann, Nature
2006;440:220-3; mouse tissues including grey-lethal animals that lack
Ostm1) shows the two proteins co-localise in late endosomes and lysosomes
and in the osteoclast ruffled border, that co-immunoprecipitation places
them in one molecular complex with Ostm1 as a beta-subunit of ClC-7, that
ClC-7 is required for Ostm1 to reach lysosomes, where the highly
glycosylated Ostm1 luminal domain is cleaved, and that in grey-lethal
mice ClC-7 protein -- but not its RNA -- is greatly reduced, falling below
10% of normal in Ostm1-deficient tissues and osteoclasts. The dependence
runs both ways: without the beta subunit the catalytic subunit is
destroyed, and without the catalytic subunit the beta subunit does not
arrive. PMID 32851177 (Zhang et al., Sci Adv 2020;6:eabb4747; cryo-EM of
the human complex) shows why they cannot be separated: the glycosylated
Ostm1 sits like a lid above CLC-7 and interacts with it extensively
within the membrane, across a domain interface the same work finds
functionally crucial. So assembly here is obligate and irreversible, and
the free catalytic subunit is retired fast.

What competing assembly draws from the same stock. For the subunits,
none, and that is worth stating rather than inventing: OSTM1 has no other
known partner in this cell or in the Complex Portal's human class-CLC
entries, and CLCN7 has no other beta subunit, unlike the P4-ATPases whose
CDC50 pools several pumps share. The contested stocks are downstream of
assembly. Each complex in transit holds one unit of the shared
`copii_available_capacity` that every ER export route in this cell buds
against, so building this exchanger competes with those. And the finished
exchanger spends the lysosomal proton pool that l08_zinc declares, which
CTNS export and SLC12A9 ammonium release also draw on, as l09_clcn7's own
notes say -- so more assembled exchanger means less acid for them, and
more lumenal chloride for the salt cohort.

What the completed assembly does. It supplies the conducting sites the
existing ChlorideAccumulation component reads: one assembled complex gives
two sites, because the CLC fold is a dimer of protomers each with its own
pathway, which is why the entry lists two of each subunit. From there the
accounting is already in place -- two chloride in and one proton out per
cycle, three negative charge equivalents inward, at a permissive voltage
that is assumed fixed. Vary OSTM1 at fixed CLCN7 and compare lumenal
chloride, acid left for CTNS and SLC12A9, and COPII occupancy.

Quantities. Measured and used as a bound, not as a rate: the
below-10%-of-normal ClC-7 protein level in Ostm1-deficient tissue (PMID
16525474). With subunit supply unchanged, a steady-state level that low
implies loss at least about tenfold faster than the assembled complex's,
so the free CLCN7 chain is retired at 1/T against the 0.1/T that l09_clcn7
assumes for assembled sites. That is derived from a steady-state
observation in mouse tissue, not a measured human degradation rate, and it
is the first thing to replace. The packet's non-dividing primary human
hepatocyte CLCN7 half-lives of 89.402 and 58.447 h (PMID 29449567 Data 2
row 894) are gene-level, whole-cell, do not distinguish free from
assembled protein, and are in hours with no mapping to T; the loss of the
assembled form already has an owner in l09_clcn7, so nothing is set from
them and no second loss is added there. Borrowed: the 1/(U U U T) pairing
for a four-subunit assembly, scaled from the 1/(U U T) three-partner
captures used elsewhere in this cell, the l11_copii Budding and
post-Golgi dispatch rates, and the 0.2/T orphan loss this cell uses for
unpaired subunits, applied to free OSTM1. Assumed: that the two CLCN7 and
two OSTM1 come together in one step. Dimerisation order is not resolved by
either structure paper here, and a stepwise path would add three
intermediates with no evidence to set their rates; the single step absorbs
them. Limiting cases: the luminal-domain cleavage PMID 16525474 reports on
arrival is not modelled, so Ostm1 is counted in one form throughout;
nothing disassembles a finished complex back into chains; and the
post-Golgi step is read as dispatch to the lysosome rather than to the
plasma membrane, which is where l09_clcn7 puts these sites. Implemented
without execution on an illustrative U,T scale; silent until the chains
are supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_clcn7 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Clc7Ostm1Assembly(Component):
    source = (
        "CPX-6321, two CLCN7 with two OSTM1. PMID 16525474 for Ostm1 "
        "as an obligate beta-subunit whose absence destroys ClC-7 "
        "protein, and PMID 32851177 for the extensive membrane "
        "interface and the Ostm1 lid above CLC-7 that make the pairing "
        "structural rather than transient. Assume all four subunits "
        "come together in one step at 1/(U U U T), scaled from the "
        "three-partner captures used elsewhere in this cell; no "
        "dimerisation order is resolved. Irreversible, as every other "
        "complex-assembly route here assumes, and consistent with a "
        "complex whose separated halves are degraded. One assembled "
        "complex yields two conducting sites, the unit l09_clcn7 "
        "counts, since each CLC protomer carries its own pathway."
    )
    catalytic: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    pair = cycle(rate=association * catalytic * catalytic * beta * beta,
                 per_cycle=[spend(2, catalytic), spend(2, beta), form(1, assembled)],
                 publish_extent=True)


class LysosomalInsertion(Component):
    source = (
        "PMID 16525474: ClC-7 is required for Ostm1 to reach "
        "lysosomes, so the complex, not either chain, is what arrives. "
        "Borrow the 0.5/T post-Golgi dispatch of l11_copii, read here "
        "as delivery to the lysosomal membrane rather than to the "
        "plasma membrane, which is where l09_clcn7 places these sites. "
        "Two conducting sites are exposed per delivered complex. No "
        "adaptor, Rab or SNARE for this leg is resolved; AP-3 and the "
        "dileucine motifs that sort CLC-7 are absorbed into the rate."
    )
    arrived: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    dispatch = parameter(0.5 / T, nonnegative=True)
    expose = cycle(rate=dispatch * arrived,
                   per_cycle=[spend(1, arrived), form(2, sites)], publish_extent=True)


# Two CLCN7 and two OSTM1 in every assembled state; the COPII state also holds
# one unit of the shared coat capacity. The delivered sites are counted one
# CLCN7 and one OSTM1 each in the pool l09_clcn7 owns.
chain, beta, assembled, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_clcn7", "er_free_ostm1", "er_clcn7_ostm1", "copii_clcn7_ostm1",
        "outbound_clcn7_ostm1", "golgi_clcn7_ostm1",
    )
)
parts: tuple[Component, ...] = (
    # Assembly competes with the fast orphan loss on each free chain.
    Access(pool=chain).named("l11b_free_clcn7_access"),
    Access(pool=beta).named("l11b_free_ostm1_access"),
    Clc7Ostm1Assembly(catalytic=chain, beta=beta,
                      assembled=assembled).named("l11b_clcn7_ostm1_assembly"),
    coat.Budding(cargo=assembled, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_clcn7_ostm1_export"),
    LysosomalInsertion(arrived=golgi, sites=active).named("l11b_clcn7_ostm1_insertion"),
    *(synthesis(pool, 0 * U / T, source=(
        "Optional folded " + label + " chain. Zero by default: no translation "
        "of it exists to reuse, and l09_clcn7 keeps its own optional insertion "
        "pulse of finished sites, which is the lumped version of this route "
        "and should be set aside when comparing resolved assembly."))
      for pool, label in ((chain, "CLCN7"), (beta, "OSTM1"))),
    degradation(chain, 1 / T, source=(
        "PMID 16525474: ClC-7 protein, but not its RNA, falls below 10% of "
        "normal in Ostm1-deficient tissues and osteoclasts. At unchanged "
        "supply that implies loss at least tenfold faster than the assembled "
        "complex's, so 1 T against the 10 T l09_clcn7 assumes for sites. "
        "Derived from a steady-state level in mouse tissue, not measured.")),
    degradation(beta, 0.2 / T, source=(
        "Assume a 5 T orphan lifetime for free OSTM1, the orphan convention "
        "this cell uses for unpaired subunits. PMID 16525474 shows Ostm1 "
        "cannot reach lysosomes without ClC-7 but does not report its "
        "stability in that state, so this is weaker than the CLCN7 figure.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
