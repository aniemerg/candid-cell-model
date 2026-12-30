"""Acid-activated SNAT7 exports lysosomal asparagine with sodium.

Reserve the same lysosomal carrier and sodium stock used for
glutamine delivery. Use exchangeable lysosomal proton equivalents as
an activation proxy. The signal is retained. Only one sodium moves
with each asparagine into the cytosol. Export competes with glutamine
supply for QARS1 and feeds asparaginase or NARS1. Assume a favorable
gradient and unmodeled lysosomal amino acid release. Do not hydrolyze
the glycoasparagine substrate of AGA to create a second source.
Use a 1 U acid activation midpoint relative to the 1 U glutamine proxy.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 1/T turnover,
a reference 1/(U T) encounter scale and escape at 0.5 to 2 times
turnover. These are illustrative timescales, independent of the
evidence for reaction identity. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_aspg import asn as asn_in
from runs.contributions.l05_snat7 import active as enzyme
from runs.contributions.l05_snat7 import sodium as na_lumen
from runs.contributions.l08_zinc import acid
from runs.contributions.l10_nak import sodium_in as na_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_zinc import lysosome
from runs.nuclear_inventory import cell


class Conversion71383(Component):
    source = (
        "RHEA:71383. Q9NVC3, PMID 28416685. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Assume independent 1 U cosubstrate midpoints. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    asn_lumen: Stock = reads_amount(U)
    na_lumen: Stock = reads_amount(U)
    asn_in: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    bound_71383: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    ki = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=capture * enzyme * asn_lumen * acid / (ki + acid),
        per_cycle=[move(1, enzyme, bound_71383), spend(1, asn_lumen)],
    )
    release = cycle(
        rate=off * bound_71383,
        per_cycle=[move(1, bound_71383, enzyme), form(1, asn_lumen)],
    )
    convert = cycle(
        rate=turnover * bound_71383 * na_lumen / (half + na_lumen),
        per_cycle=[
            move(1, bound_71383, enzyme),
            spend(1, na_lumen),
            form(1, asn_in),
            form(1, na_in),
        ],
        publish_extent=True,
    )


asn_lumen = cell.stock(lysosome, "asparagine", U)
bound_71383 = cell.stock(lysosome, "snat7_asparagine_bound_asn_lumen_71383", U)
parts: tuple[Component, ...] = (
    Conversion71383(
        enzyme=enzyme, asn_lumen=asn_lumen, na_lumen=na_lumen,
        asn_in=asn_in, na_in=na_in, bound_71383=bound_71383, acid=acid,
    ).named("met_snat7_asparagine_71383"),
    Access(pool=bound_71383, ceiling=4 / T).named("met_snat7_asparagine_71383_bound_access"),
)
start: dict[Stock, Quantity] = {
    asn_lumen: 0 * U,
    bound_71383: 0 * U,
}
