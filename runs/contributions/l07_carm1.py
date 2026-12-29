"""R-HSA-5205822. Nuclear CARM1 makes H3R17me2a in two SAM transfers.

PMC2034666 Fig 5 reports fivefold enhanced methylation efficiency on
K18-acetylated H3 peptide via increased turnover. Borrow that ratio
for both steps, assuming independent mixing of R17 and K18 states on
the same 3.75 U H3 subset. K18ac is not consumed. Exclude the separate
0.25 U K18/K23 cohort. R17 uses mature histone numbering.

PMID 21172665 supports TDRD3 recognition of both asymmetric marks.
At matched PRMT1 compare low and high K18ac for TDRD3 partition
between H3 and H4. Each contact holds one marked tail. Count each
dimethylated site twice in the methyl budget even while occupied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_k18 import k18ac
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prmt1 import asymmetric
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class CarmTransfer(Component):
    source = "Borrow PRMT1 0.25/(U² T) basal encounter. Assume distributive catalysis."
    enzyme: Stock = reads_amount(U)
    acetylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    gain = parameter(5, nonnegative=True)
    write = cycle(rate=activity * enzyme * donor * substrate * (1 + (gain - 1) * acetylated / (3.75 * U)),
                  per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


class TudorContact(BAF45Binding):
    source = "Assume equal 1/(U T) encounter and 2 T occupancy for both TDRD3 substrates."


active, bare, mono, double, reader, held3, held4 = (cell.stock(nucleus, name, U) for name in (
    "active_carm1_sites", "h3r17_free", "h3r17_me1", "h3r17_me2a", "free_tdrd3",
    "tdrd3_h3r17me2a", "tdrd3_h4r3me2a",
))
parts: tuple[Component, ...] = (
    *(CarmTransfer(enzyme=active, acetylated=k18ac, donor=sam, spent=sah,
                   substrate=x, product=y).named(name) for x, y, name in (
                       (bare, mono, "carm1_r17_first"), (mono, double, "carm1_r17_second"))),
    TudorContact(scaffold=double, partner=reader, assembled=held3).named("tdrd3_h3"),
    TudorContact(scaffold=asymmetric, partner=reader, assembled=held4).named("tdrd3_h4"),
    RemodelerAccess(pool=reader).named("tdrd3_access"),
    *(synthesis(s, 0 * U / T, source="Optional nuclear cohort.") for s in (active, reader)),
    *(degradation(s, 0.1 / T, source="Assume 10 T free lifetime like PRMT1.") for s in (active, reader)),
)
start: dict[Stock, Quantity] = {
    active: 0 * U, bare: 3.75 * U, mono: 0 * U, double: 0 * U, reader: 0 * U, held3: 0 * U, held4: 0 * U,
}
