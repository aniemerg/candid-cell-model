"""CPX-577 human respiratory complex I. A second output of the holoenzyme.

Complex Portal CPX-577 (ECO:0005547, human table line 189) lists the
44 subunits with flavin and iron-sulfur cofactors. Subunit copy
numbers are unresolved there. Limiting subunits and competing
assemblies are already followed through l10_acp, l10_ndufa8,
l03_ndufa6, l03_dmac1 and the l03_nduf and l03_mtnd cohorts, and
l10_complex_i lets the finished enzyme oxidize NADH, reduce Q and
add four gradient equivalents. This module adds no assembly step.

What the same finished enzyme also does: PMID 16682634 (Kussmaul and
Hirst 2006, complex I isolated from bovine heart mitochondria). One
electron passes from fully reduced flavin to O2 in an empty NADH
site. The product is mainly superoxide. The rate is bimolecular in
O2 and reduced flavin, and a preequilibrium with NADH and NAD+ sets
the reduced fraction. So a more reduced matrix NAD pool raises the
leak. The flavin faces the matrix, so the radical joins the matrix
superoxide that l03_sod2 dismutates and that had no source.

Per event one NADH gives both electrons to two O2. No Q is reduced
and no gradient equivalent is added, so the leak competes with
l10_complex_i turnover for NADH. Protons are buffered. Borrowed
from bovine enzyme for the human complex. Reverse electron
transport and the Q-site route are not modeled.

Niu PMID 35579278 EV2 Tab3 hepatocyte medians run from 1.28e5
(NDUFS7) to 3.34e6 (NDUFS3) copies per cell across subunits, so
holoenzyme copies are bounded by the scarcest and no U scale is
taken from them. Mathieson PMID 29449567 half-lives of 72 to 390 h
are not applied. Loss stays with l10_complex_i.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_sod2 import radical
from runs.contributions.l03_tmlhe import oxygen
from runs.contributions.l10_complex_i import core, stable


class FlavinLeak(Component):
    source = (
        "PMID 16682634 rate form: first order in O2 and in the reduced, "
        "nucleotide-free flavin fraction. Assumed fraction NADH over "
        "(1 U + NADH + NAD+), equal weights, since the dissociation "
        "constants and potentials have no mapping to U. The 1 U term "
        "keeps an empty NAD pool at zero leak. Assumed coefficient "
        "0.01/(U T), one hundredth of the l10_complex_i unit turnover "
        "at unit O2 and a fully reduced pool. It absorbs O2 solubility "
        "and site occupancy. Equal with and without NDUFA7. Catalyst "
        "retained."
    )
    core: Stock = reads_amount(U)
    stable: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    leak = parameter(0.01 / (U * T), nonnegative=True)
    escape = cycle(
        rate=leak * (core + stable) * gas * reduced / (1 * U + reduced + oxidized),
        per_cycle=[move(1, reduced, oxidized), spend(2, gas), form(2, radical)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    FlavinLeak(core=core, stable=stable, reduced=nadh, oxidized=nad, gas=oxygen,
               radical=radical).named("l03b_complex_i_flavin_leak"),
)
# No new stock. Matrix NADH, oxygen and superoxide keep their owners'
# policies. Illustrative comparison: at fixed complex I raise matrix
# NADH over NAD+ or withhold oxidized Q and follow SOD2 turnover and
# peroxide. Two superoxide formed per escape extent.
start: dict[Stock, Quantity] = {}
