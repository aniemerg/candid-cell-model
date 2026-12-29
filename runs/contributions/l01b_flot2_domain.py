"""Q14254 FLOT2. Supply the flotillin microdomain from its two subunits,
so the scarcer of FLOT1 and FLOT2 limits the docking sites that l01_salm4
reads.

Which subunit is limiting. The record's firm evidence for FLOT2 is
GO:0016600, part_of flotillin complex (IDA, PMID 21696602); the function
lead, "May be involved in epidermal cell adhesion", names no partner and
is not used. l01_salm4 already supplies the product of that complex as
one pool, neuronal_flot1_flot2_domains, named for both subunits and fed
by nothing: it is an operator-set input, so no subunit can limit it.
This writes the assembly instead, one FLOT1 and one FLOT2 per domain
equivalent, and leaves the existing pulse working beside it.

Measured, and what it supports. The hepatocyte half-lives of the two
subunits are nearly the same (Mathieson et al., PMID 29449567, Data 2:
FLOT1 76.883 and 73.713 h, row 1670; FLOT2 79.116 and 76.105 h,
row 1671, all with r2 at or above 0.997), which is what one expects of
two chains that leave together as one complex rather than separately.
Each free pool is given its own measured rate on this cell's 10 min per
T clock, so neither is borrowed from the other. The totals are
whole-cell hepatocyte values and the cohort here is neuronal, so the
tissue is borrowed; applied once, to the free chains, with an assembled
domain carrying no loss.

What another component sees. SALM4 docks on these domains in l01_salm4
and competes there with its SALM3 cis contact, so a shortage of either
subunit now reaches that partition. The domain is formed, not consumed,
by this file: SALM4 keeps the only draw on it.

Assumed: one of each subunit per domain equivalent, which is a
bookkeeping unit and not a measured ratio, since flotillin microdomains
are hetero-oligomers of unresolved size; irreversible assembly over the
pulse, with no disassembly route; and nothing about palmitoylation,
myristoylation or membrane insertion, which this cell does not resolve
for these chains. Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_salm4 import domain
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DomainAssembly(Component):
    source = (
        "GO:0016600 (IDA, PMID 21696602) supports FLOT2 as part of the "
        "flotillin complex, and the pool it feeds is named for both "
        "chains. Borrowed: the irreversible 1/(U T) assembly at unit "
        "partners this cell uses for stable subunit additions, the same "
        "scale as the pointed-end and coat additions. No assembly rate is "
        "measured for human flotillins in the cited record."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=assembly * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, domain)],
                 publish_extent=True)


first = cell.stock(cytosol, "free_flot1", U)
second = cell.stock(cytosol, "free_flot2", U)
parts: tuple[Component, ...] = (
    DomainAssembly(first=first, second=second, domain=domain).named("l01b_flotillin_domain"),
    Access(pool=first).named("l01b_free_flot1_access"),
    Access(pool=second).named("l01b_free_flot2_access"),
    synthesis(first, 0 * U / T,
              source="Optional neuronal FLOT1 pulse, off by default. No Translation makes "
                     "it yet and neither chain has a copy number in the hepatocyte table."),
    synthesis(second, 0 * U / T, source="Optional neuronal FLOT2 pulse, off by default."),
    degradation(first, 0.693147 / (75.298 * 6 * T),
                source="PMID 29449567 Data 2 row 1670, FLOT1 76.883 and 73.713 h in "
                       "non-dividing primary human hepatocytes, mean at 10 min per T."),
    degradation(second, 0.693147 / (77.6105 * 6 * T),
                source="PMID 29449567 Data 2 row 1671, FLOT2 79.116 and 76.105 h in "
                       "non-dividing primary human hepatocytes, mean at 10 min per T."),
)
# Compare domains and SALM4 partition across matched subunit pulses, and
# with one subunit withheld. Each domain equivalent holds one of each
# chain, counted once in each balance until the domain is taken up.
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
